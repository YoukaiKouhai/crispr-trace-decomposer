import os
from Bio import SeqIO
import numpy as np

from Bio.Align import PairwiseAligner
import matplotlib.pyplot as plt

from scipy.optimize import nnls

class TideAnalyzer:
    def __init__(self, control_ab1_file, edited_ab1_file, sgRNA_sequence):
        """
        Initialize the TideAnalyzer with file paths and the sgRNA sequence.

        Parameters:
        - control_ab1_file: str, path to the wild-type/control .ab1 file
        - edited_ab1_file: str, path to the edited/test sample .ab1 file
        - sgRNA_sequence: str, 20-nt sgRNA DNA sequence (no PAM)
        """
        self.control_file = control_ab1_file
        self.edited_file = edited_ab1_file
        self.sgRNA_sequence = ''.join(filter(lambda x: x in "ATCGatcg", sgRNA_sequence.upper()))
        self.cut_site_offset = 17  # default Cas9 cut between sgRNA bases 17 and 18

        print(f"[Init] Control file: {self.control_file}")
        print(f"[Init] Edited file: {self.edited_file}")
        print(f"[Init] sgRNA sequence (cleaned): {self.sgRNA_sequence}")
        print(f"[Init] Expected cut site: between bases {self.cut_site_offset} and {self.cut_site_offset + 1} of sgRNA")

        self.control_trace = None
        self.edited_trace = None
        self.control_seq = ""
        self.edited_seq = ""
        self.cut_site_index = None

    def parse_ab1_file(self, file_path):
        """
        Parses an AB1 file to extract basecalls and trace data.

        Returns:
        - basecalls: list of base calls (e.g., ['A', 'T', 'C', ...])
        - trace_data: dict with keys 'A', 'T', 'C', 'G' and arrays of intensities
        """
        print(f"[Parse] Reading file: {file_path}")
        record = SeqIO.read(file_path, "abi")

        basecalls = list(str(record.seq))
        print(f"[Parse] Extracted {len(basecalls)} basecalls")

        # Extract the trace data for each channel
        trace_data = {
            'A': np.array(record.annotations['abif_raw']['DATA9']),
            'C': np.array(record.annotations['abif_raw']['DATA10']),
            'G': np.array(record.annotations['abif_raw']['DATA11']),
            'T': np.array(record.annotations['abif_raw']['DATA12'])
        }
        print(f"[Parse] Extracted trace data for A, C, G, T channels")

        return basecalls, trace_data

    def load_traces(self):
        """
        Loads and parses both control and edited traces.
        """
        print("[Load] Parsing control file...")
        self.control_seq, self.control_trace = self.parse_ab1_file(self.control_file)

        print("[Load] Parsing edited file...")
        self.edited_seq, self.edited_trace = self.parse_ab1_file(self.edited_file)

        print("[Load] Both control and edited traces loaded.")

    def find_cut_site(self):
        """
        Finds the cut site in the control sequence based on the sgRNA sequence.
        Sets the cut_site_index relative to the start of the sequence.
        """
        print("[Cut Site] Searching for sgRNA sequence in the control sequence...")

        # Flatten basecalls if not already done
        if isinstance(self.control_seq, list):
            control_sequence_str = ''.join(self.control_seq)
        else:
            control_sequence_str = str(self.control_seq)

        sgRNA_pos = control_sequence_str.upper().find(self.sgRNA_sequence)
        if sgRNA_pos == -1:
            raise ValueError(f"sgRNA sequence '{self.sgRNA_sequence}' not found in control sequence.")
        
        self.cut_site_index = sgRNA_pos + self.cut_site_offset
        print(f"[Cut Site] sgRNA found at position {sgRNA_pos}. Expected cut site at index {self.cut_site_index}.")

    def run_phase_1(self):
        """
        Runs all Phase 1 operations: load data and find the cut site.
        """
        self.load_traces()
        self.find_cut_site()
        print("[Phase 1] Complete.")

    def align_traces(self):
        """
        Align control and edited basecall sequences in the region before the cut site using PairwiseAligner.
        """
        print("[Align] Aligning sequences...")

        # Define the alignment window
        alignment_start = 100
        alignment_end = max(self.cut_site_index - 10, alignment_start + 50)

        print(f"[Align] Using alignment window: {alignment_start} to {alignment_end}")

        # Subset the sequences for alignment
        control_subseq = ''.join(self.control_seq[alignment_start:alignment_end])
        edited_subseq = ''.join(self.edited_seq[alignment_start:alignment_end])

        # Set up the aligner
        aligner = PairwiseAligner()
        aligner.mode = 'global'
        aligner.match_score = 2
        aligner.mismatch_score = -1
        aligner.open_gap_score = -2
        aligner.extend_gap_score = -0.5

        # Perform alignment
        alignments = aligner.align(control_subseq, edited_subseq)

        if alignments:
            best_alignment = alignments[0]
            print("[Align] Best alignment:")
            print(best_alignment)  # this automatically formats the aligned sequences and score
        else:
            print("[Align] No alignment found!")

    def determine_decomposition_window(self, max_indel_size=10):
        """
        Set the decomposition window downstream of the cut site.
        """
        left = self.cut_site_index + max_indel_size + 5
        right = len(self.control_seq) - 5  # Avoid low-quality tail

        print(f"[Window] Decomposition window: {left} to {right}")
        return left, right

    def plot_chromatogram(self):
        """
        Plot chromatograms for control and edited traces.
        """
        print("[Plot] Plotting chromatograms...")

        plt.figure(figsize=(14, 6))
        colors = {'A': 'green', 'C': 'blue', 'G': 'black', 'T': 'red'}

        for base in ['A', 'C', 'G', 'T']:
            control_channel = self.control_trace[base]
            edited_channel = self.edited_trace[base]

            plt.plot(control_channel, label=f"Control {base}", color=colors[base], alpha=0.5)
            plt.plot(edited_channel, label=f"Edited {base}", color=colors[base], linestyle='--', alpha=0.7)

        plt.title('Chromatogram Comparison: Control vs Edited')
        plt.xlabel('Trace Position')
        plt.ylabel('Signal Intensity')
        plt.legend()
        plt.savefig("ChromatogramGraph.png")
        # plt.show()

    def run_phase_2(self):
        """
        Runs Phase 2 operations.
        """
        self.align_traces()
        self.determine_decomposition_window()
        self.plot_chromatogram()
        print("[Phase 2] Complete.")

    def simulate_indels(self, max_indel_size=1):
        """
        Generate simulated sequences for WT, +1 insertions, and -1 deletions
        within the decomposition window.

        Parameters:
        - max_indel_size: maximum indel size (default 1 for TIDE core method)

        Returns:
        - simulated_sequences: dict with keys like 'WT', 'ins_123', 'del_123' mapped to sequences
        """
        left, right = self.determine_decomposition_window()
        ref_seq = ''.join(self.control_seq[left:right])
        simulated_sequences = {'WT': ref_seq}

        bases = ['A', 'T', 'C', 'G']
        print(f"[Simulate] Simulating ±1 indels in window {left}-{right} (length {len(ref_seq)})")

        # Insertions
        for i in range(len(ref_seq)):
            for base in bases:
                new_seq = ref_seq[:i] + base + ref_seq[i:]
                key = f'ins_{i}_{base}'
                simulated_sequences[key] = new_seq

        # Deletions
        for i in range(len(ref_seq)):
            new_seq = ref_seq[:i] + ref_seq[i+1:]
            key = f'del_{i}'
            simulated_sequences[key] = new_seq

        print(f"[Simulate] Total simulated sequences: {len(simulated_sequences)}")
        return simulated_sequences

    def simulate_trace_profiles_dummy(self, simulated_sequences):
        """
        Placeholder: Convert simulated sequences into synthetic trace profiles.

        For now, this function returns dummy uniform traces. You should later
        replace this with a model that predicts signal intensities.

        Returns:
        - trace_profiles: dict mapping keys (e.g., 'WT', 'ins_123_A') to fake trace arrays
        """
        print("[Simulate] Generating dummy trace profiles (placeholder)...")
        trace_profiles = {}
        for key, seq in simulated_sequences.items():
            trace = {
                'A': np.random.rand(len(seq)),
                'C': np.random.rand(len(seq)),
                'G': np.random.rand(len(seq)),
                'T': np.random.rand(len(seq))
            }
            trace_profiles[key] = trace
        print(trace_profiles)
        return trace_profiles
    
    def simulate_trace_profiles_realistic(self, simulated_sequences, ref_seq_key='WT'):
        """
        Generate simulated trace profiles by shifting WT trace according to indel positions.

        Parameters:
            simulated_sequences (dict): Simulated sequences keyed by indel type.
            ref_seq_key (str): Key for the wild-type reference sequence in the dict.

        Returns:
            dict: Simulated trace profiles for each sequence.
        """
        print("[Simulate] Generating realistic trace profiles using WT trace shifting...")
        left, right = self.determine_decomposition_window()
        wt_trace_window = {
            base: self.control_trace[base][left:right] for base in "ACGT"
        }

        trace_profiles = {}

        wt_seq = simulated_sequences[ref_seq_key]
        seq_length = len(wt_seq)

        for key, seq in simulated_sequences.items():
            if key == ref_seq_key:
                trace_profiles[key] = wt_trace_window
                continue

            trace = {base: [] for base in 'ACGT'}

            if len(seq) == seq_length + 1:  # insertion
                for i in range(len(seq)):
                    if i < len(wt_seq) and seq[i] != wt_seq[i]:
                        insert_base = seq[i]
                        break
                else:
                    insert_base = 'N'

                for base in 'ACGT':
                    inserted_val = np.mean(wt_trace_window[base]) * 0.2
                    trace[base] = list(wt_trace_window[base])
                    trace[base].insert(i, inserted_val)
                    trace[base] = np.array(trace[base])[:len(wt_trace_window[base])]  # clip to length

            elif len(seq) == seq_length - 1:  # deletion
                del_index = None
                for i in range(len(wt_seq)):
                    if wt_seq[:i] + wt_seq[i+1:] == seq:
                        del_index = i
                        break
                if del_index is not None:
                    for base in 'ACGT':
                        trace[base] = np.delete(wt_trace_window[base], del_index)
                        trace[base] = np.pad(trace[base], (0, 1), constant_values=0)
                else:
                    trace = {b: wt_trace_window[b].copy() for b in 'ACGT'}
            else:
                trace = {b: wt_trace_window[b].copy() for b in 'ACGT'}

            trace_profiles[key] = trace

        print(f"[Simulate] Realistic trace profiles generated: {len(trace_profiles)} total.")
        return trace_profiles

    def run_phase_3(self):
        """
        Runs Phase 3: Simulate indel sequences and trace profiles.
        """
        print("[Phase 3] Starting simulation of indels and traces...")
        self.simulated_sequences = self.simulate_indels()
        self.simulated_realistic_traces = self.simulate_trace_profiles_realistic(self.simulated_sequences)
        print("[Phase 3] Complete.")


    def nnls_calculation(self, simulated_traces):
        """
        Constructs matrix A and vector B, then solves for X using NNLS.

        Parameters:
            simulated_traces (dict): Simulated trace profiles from Phase 3.
        """
        print("[Phase 4] Constructing matrix A and vector B...")

        left, right = self.determine_decomposition_window()
        window_size = right - left

        trace_keys = sorted(simulated_traces.keys())  # consistent column order
        #trace_keys = [k for k in sorted(simulated_traces.keys()) if k != "del_0"]
        num_simulations = len(trace_keys)

        # Matrix A: shape (4 * window_size, num_simulations)
        A = np.zeros((4 * window_size, num_simulations))

        # Fill A with simulated traces (flattened ACGT per sequence)
        for col_idx, key in enumerate(trace_keys):
            profile = simulated_traces[key]
            flat_trace = np.concatenate([
                profile['A'], profile['C'], profile['G'], profile['T']
            ])
            flat_sum = np.sum(flat_trace)
            if flat_sum > 0:
                A[:, col_idx] = flat_trace / flat_sum
            else:
                A[:, col_idx] = flat_trace  # leave unnormalized if sum is zero

        # Vector B: observed trace from edited file in decomposition window
        B = np.concatenate([
            self.edited_trace['A'][left:right],
            self.edited_trace['C'][left:right],
            self.edited_trace['G'][left:right],
            self.edited_trace['T'][left:right]
        ])
        b_sum = np.sum(B)
        if b_sum > 0:
            B = B / b_sum
        else:
            print("[Warning] Observed trace B sums to zero.")

        print("[Phase 4] Solving NNLS: [A]*[x] = [B]...")
        X, rnorm = nnls(A, B)

        # Normalize output frequencies so they sum to 1
        total = np.sum(X)
        if total > 0:
            X = X / total

        # Map frequencies back to their keys
        frequencies = {key: float(freq) for key, freq in zip(trace_keys, X)}

        print("[Phase 4] Indel frequency estimation complete.")
        for k, v in frequencies.items():
            if v > 0.01:  # print only relevant results
                print(f"  {k}: {v:.2%}")

        self.indel_frequencies = frequencies  # optionally store for later use

    def plot_indel_spectrum(self, top_n=15):
        """
        Plot a bar chart of the top N indel frequencies from NNLS output.
        """
        if not hasattr(self, 'indel_frequencies'):
            raise ValueError("No indel frequencies found. Run Phase 4 first.")

        # Sort frequencies
        sorted_freqs = sorted(self.indel_frequencies.items(), key=lambda x: -x[1])
        top_indels = sorted_freqs[:top_n]

        if not top_indels:
            print("[Plot] No indels to plot.")
            return

        labels, values = zip(*top_indels)


        plt.figure(figsize=(10, 5))
        bars = plt.bar(labels, values, color='skyblue')
        plt.xticks(rotation=45, ha='right')
        plt.ylabel("Frequency")
        plt.title("Top Indel Frequencies")
        plt.ylim(0, 1.0)

        for bar, val in zip(bars, values):
            plt.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.01,
                    f"{val:.2%}", ha='center', va='bottom')

        plt.tight_layout()
        plt.savefig("indel_spectrum.png")
        plt.show()

    def inspect_deletion_position(self, simulated_sequences, deletion_key="del_0"):
        """
        Align del_0 sequence to WT and identify which base was deleted.
        """
        wt = simulated_sequences['WT']
        del_seq = simulated_sequences.get(deletion_key)

        if not del_seq:
            print(f"[Inspect] {deletion_key} not found.")
            return

        for i in range(len(wt)):
            if wt[:i] + wt[i+1:] == del_seq:
                deleted_base = wt[i]
                print(f"[Inspect] {deletion_key} deletes base '{deleted_base}' at position {i}")
                return

        print(f"[Inspect] Could not determine deletion site for {deletion_key}")

    def run_phase_4(self,simulated_traces,simulated_sequences):
        self.nnls_calculation(simulated_traces)
        self.plot_indel_spectrum()
        self.inspect_deletion_position(simulated_sequences, deletion_key="del_0")
        print("[Phase 4] Complete.")


if __name__ == "__main__":
    control_ab1 = "example1.ab1"
    edited_ab1 = "example2.ab1"
    sgRNA = "ATCACTCTCGGCATGGACGA"

    analyzer = TideAnalyzer(control_ab1, edited_ab1, sgRNA)
    analyzer.run_phase_1()
    analyzer.run_phase_2()
    analyzer.run_phase_3()
    analyzer.run_phase_4(analyzer.simulated_realistic_traces, analyzer.simulated_sequences)


