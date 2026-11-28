"""Regression checks for base coordinates, mixture signs and AB1 upload streams."""
import io
import unittest
from unittest.mock import patch

import numpy as np
from Bio.Seq import reverse_complement

from AustinWong_TIDE import EXAMPLE, Read, TideAnalyzer, find_cut, read_ab1
from AustinWong_TIDE_DASH import app


class TraceRegression(unittest.TestCase):
    def test_bundled_ab1_pair(self):
        result = TideAnalyzer(*EXAMPLE).decompose_traces()
        self.assertEqual((result["cut"], result["offset"], result["window"]), (205, 0, [220, 310]))
        self.assertAlmostEqual(result["r2"], .97726, places=4)
        self.assertEqual(max((r for r in result["spectrum"] if r["size"]),
                             key=lambda r: r["percent"])["size"], -1)
        self.assertTrue(result["warnings"])
        read = read_ab1(EXAMPLE[0])
        strongest_channel = "".join("ACGT"[i] for i in read.peaks.argmax(axis=1))
        self.assertEqual(strongest_channel[100:160], read.sequence[100:160])

    def test_identical_reads(self):
        result = TideAnalyzer(EXAMPLE[0], EXAMPLE[0], EXAMPLE[2]).decompose_traces()
        self.assertAlmostEqual(result["r2"], 1)
        self.assertAlmostEqual(result["efficiency"], 0)
        self.assertIsNone(result["composition"])

    def test_guide_orientation_and_validation(self):
        seq = "A" * 50 + reverse_complement(EXAMPLE[2]) + "C" * 50
        self.assertEqual(find_cut(seq, EXAMPLE[2]), (53, "reverse"))
        for invalid in ["ACGT", "A" * 19 + "N", "A" * 20]:
            with self.assertRaises(ValueError):
                find_cut(seq, invalid)
        with self.assertRaisesRegex(ValueError, "2 matches"):
            find_cut(EXAMPLE[2] * 2, EXAMPLE[2])

    def test_known_mixture_with_read_offset(self):
        ref = read_ab1(EXAMPLE[0])
        cut, _ = find_cut(ref.sequence, EXAMPLE[2])
        # Assemble a 60% zero-shift, 25% deletion (2 bp), 15% insertion (1 bp) mixture.
        signal = ref.peaks.copy()
        rows = np.arange(cut + 1, len(signal) - 2)
        signal[rows] = .6*ref.peaks[rows] + .25*ref.peaks[rows + 2] + .15*ref.peaks[rows - 1]
        signal[cut] = .6*ref.peaks[cut] + .25*ref.peaks[cut + 2] + np.array([0, 0, 40, 0])
        for offset in (-9, 7):
            with self.subTest(offset=offset):
                if offset < 0:
                    obs, seq = signal[-offset:], ref.sequence[-offset:]
                else:
                    obs = np.vstack([signal[:offset], signal])
                    seq = ref.sequence[:offset] + ref.sequence
                edited = Read(seq, obs, obs, np.arange(len(obs)))
                with patch("AustinWong_TIDE.read_ab1", side_effect=[ref, edited]):
                    result = TideAnalyzer(*EXAMPLE).decompose_traces(max_indel=3)
                self.assertEqual(result["offset"], offset)
                fitted = {r["size"]: r["percent"] for r in result["spectrum"]}
                np.testing.assert_allclose([fitted[-2], fitted[0], fitted[1]], [25, 60, 15], atol=1e-8)
                self.assertAlmostEqual(result["composition"]["G"], 100.)

    def test_web_upload_and_bad_input(self):
        with app.test_client() as client:
            data = {name: (io.BytesIO(path.read_bytes()), path.name) for name, path in
                    zip(("control", "edited"), EXAMPLE[:2])}
            response = client.post("/api/analyze", data={**data, "cut_after": "187"})
            self.assertEqual(response.status_code, 200, response.get_json().get("error"))
            self.assertEqual(response.json["window"], [202, 310])
            self.assertEqual(len(response.json["images"]), 4)
            for data in [{}, {"example": "1", "guide": "invalid"},
                         {"example": "1", "guide": EXAMPLE[2], "end": "200"}]:
                self.assertEqual(client.post("/api/analyze", data=data).status_code, 400)


if __name__ == "__main__":
    unittest.main()
