"use strict";
const byId = id => document.getElementById(id);
const bases = ["A","C","G","T"];
const dyes = ["#15815e","#346cca","#3e4655","#bd4559"];
const buttons = [...document.querySelectorAll("[data-view]")];
let view = "spectrum";

function line(x,y,name,color,extras={}) {
  return {type:"scatter",mode:"lines",x,y,name,line:{color,width:1.7},...extras};
}
function chart(r, synthetic) {
  const {truth} = REPORTS.benchmark;
  const layout = {
    margin:{l:55,r:16,t:54,b:52},paper_bgcolor:"#fff",plot_bgcolor:"#fff",
    font:{family:"Segoe UI, sans-serif",color:"#213942"},legend:{orientation:"h",x:0,y:1.15},
    xaxis:{title:{text:"Control base position"},gridcolor:"#e5ecea"},
    yaxis:{title:{text:"Intensity"},gridcolor:"#e5ecea"},hovermode:"closest"
  };
  const traces = [];
  let caption;
  if (view === "spectrum") {
    const sizes = r.spectrum.map(row=>row.size);
    traces.push({type:"bar",x:sizes,y:r.spectrum.map(row=>row.percent),name:"Recovered",marker:{color:"#117d73"}});
    if (synthetic) traces.push({type:"scatter",mode:"markers",x:sizes,y:sizes.map(s=>truth[s]??0),
      name:"Ground truth",marker:{symbol:"diamond",size:8,color:"#a54d26"}});
    layout.xaxis.title.text="Signed shift (bp)";
    layout.yaxis.title.text="Frequency (%)";
    caption="Negative shifts represent deletions. The existing solver scales recovered frequencies to sum to 100 × R².";
  } else if (view === "traces") {
    for (const [j,trace] of r.traces.entries()) {
      bases.forEach((name,i)=>traces.push(line(trace.x,trace.signal[i],name,dyes[i],{
        yaxis:j?"y2":"y",legendgroup:name,showlegend:j===0
      })));
    }
    layout.yaxis.domain=[.56,1];layout.yaxis.title.text="Control";
    layout.yaxis2={domain:[0,.44],title:{text:"Mixed"},gridcolor:"#e5ecea"};
    layout.xaxis.anchor="y2";
    layout.shapes=[{type:"line",x0:r.cut+.5,x1:r.cut+.5,y0:0,y1:1,yref:"paper",line:{color:"#81592a",dash:"dot"}}];
    caption="Both chromatograms share the horizontal zoom range. The dotted line marks the boundary between two called bases. Double-click to reset the zoom.";
  } else if (view === "fit") {
    const i=bases.indexOf(byId("channel").value), f=r.reconstruction;
    traces.push(line(f.x,f.observed[i],"Observed",dyes[i]));
    if (byId("overlay").checked) traces.push(line(f.x,f.fitted[i],"NNLS reconstruction","#bc622f",{line:{color:"#bc622f",dash:"dot",width:2.3}}));
    caption="Each point is a sampled peak in the decomposition window. The overlay uses the original fitted coefficients, before percentage scaling.";
  } else {
    traces.push(line(r.qc.x,r.qc.control,"Control","#314b64"),line(r.qc.x,r.qc.edited,"Mixed","#117d73"));
    layout.yaxis.title.text="Aberrant signal (%)";
    layout.shapes=[{type:"rect",x0:r.window[0],x1:r.window[1],y0:0,y1:1,yref:"paper",
      fillcolor:"rgba(17,125,115,.09)",line:{width:0},layer:"below"}];
    caption="Aberrant signal is the fraction of intensity inconsistent with the control base call. Shading marks the fit window.";
  }
  byId("caption").textContent=caption;
  const div=byId("chart");div.setAttribute("role","group");div.setAttribute("aria-label",caption);
  Plotly.react(div,traces,layout,{responsive:true,displaylogo:false,toImageButtonOptions:{format:"png",scale:3},
    modeBarButtonsToRemove:["select2d","lasso2d"]});
}
function display() {
  const key=byId("dataset").value, synthetic=key==="synthetic", r=REPORTS[key], b=REPORTS.benchmark;
  byId("source").textContent=synthetic?"Seed 42 · Artificial four-channel chromatograms with a known mixture.":"Measured Sanger traces from the two bundled AB1 files.";
  byId("editing").textContent=r.efficiency.toFixed(2)+"%";
  byId("r2").textContent=r.r2.toFixed(4);
  byId("window").textContent=r.window.join("–");
  byId("note").textContent="Upstream aberrant signal averaged "+r.upstream[0].toFixed(2)+"% in the control and "+r.upstream[1].toFixed(2)+"% in the mixed sample. "+r.warnings.join(" ");
  byId("second-title").textContent=synthetic?"Recovery error":"Input files";
  byId("second-note").textContent=synthetic?
    "Across all 11 fitted classes, MAE is "+b.mae.toFixed(3)+" pp, RMSE is "+b.rmse.toFixed(3)+" pp, and the maximum absolute error is "+b.maximum.toFixed(3)+" pp.":
    "example1.ab1 and example2.ab1 each contain 325 calls. The saved guide places the cut after base "+r.cut+". Ground-truth frequencies are unknown.";
  byId("csv").href="./"+key+"-spectrum.csv";
  const headings=["Shift (bp)","Recovered (%)",...(synthetic?["Truth (%)","Abs. error (pp)"]:[]),"Approx. p"];
  const row=document.createElement("tr");
  for(const name of headings) {const th=document.createElement("th");th.scope="col";th.textContent=name;row.append(th);}
  byId("head").replaceChildren(row);
  byId("rows").replaceChildren(...r.spectrum.map(s=>{
    const tr=document.createElement("tr"), actual=b.truth[s.size]??0;
    const values=[s.size,s.percent.toFixed(3),...(synthetic?[actual,Math.abs(actual-s.percent).toFixed(3)]:[]),s.p===0?"< 1e−300":s.p.toPrecision(3)];
    for(const v of values) tr.insertCell().textContent=v;
    return tr;
  }));
  buttons.forEach(btn=>btn.setAttribute("aria-pressed",String(btn.dataset.view===view)));
  byId("fit-tools").hidden=view!=="fit";
  chart(r,synthetic);
}
buttons.forEach(btn=>btn.addEventListener("click",()=>{view=btn.dataset.view;display();}));
for(const id of ["dataset","channel","overlay"]) byId(id).addEventListener("change",display);
display();
