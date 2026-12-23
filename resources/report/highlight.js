"use strict";
/* A section of its own for the tests named in resources/report/highlights/.
   Added by build_ancestry_report.py after the page's own script, and only when
   the results contain those tests. */
{
const own=()=>D?.ancient?.qpadm?.highlight;
const verdict=m=>!m.feasible||m.p<.01?["bad","Does not fit","no"]:m.p<.05?["wrn","Borderline","border"]:["ok","Fits","yes"];
const pv=p=>p<.001?p.toExponential(1):p.toFixed(3);
const card=()=>{const h=own(),box=$("#p-ancient .stack");if(!h||!box||$("#ahl"))return;
 const el=document.createElement("div");el.className="card";el.id="ahl";
 el.innerHTML=`<div class="head"><h2>${esc(h.title)}</h2></div><p>${esc(h.intro)}</p>`+h.tests.map(t=>{const m=D.ancient.qpadm.models.find(x=>x.id===t.id),[c,word,k]=verdict(m);
  return`<div style="border-top:1px solid var(--line);margin-top:20px;padding-top:18px"><div class="head"><h3>${esc(t.name)}</h3><span class="${c}" style="font-size:17px;font-weight:600">${word}</span></div><p style="font-size:13px;color:var(--mut);margin:2px 0 8px">${esc(t.people)}, p = ${pv(m.p)}</p><p>${esc(t[k])}</p></div>`}).join("")
  +`<div class="src">Source: ${esc(D.ancient.qpadm.source)}. The numbers are in Model quality, further down.</div>`;
 const first=box.querySelector(":scope > .note");first?first.after(el):box.prepend(el)};
const note=()=>{const h=own(),box=$("#p-global .stack");if(!h?.global_note||!box||$("#ghl"))return;
 const el=document.createElement("div");el.className="note";el.id="ghl";el.innerHTML=`${esc(h.global_note)} <button class="link">${esc(h.global_link)}</button>`;
 box.prepend(el);el.querySelector("button").onclick=()=>go("ancient",true)};
/* The page redraws a tab from scratch, so add these again each time. */
const ancient=renderAncient,global=renderGlobal;
renderAncient=function(){ancient();card()};
renderGlobal=function(){global();note()};
card();note();
}
