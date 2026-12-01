"use strict";
globalThis.LedgerDiscovery = (() => {
  const V=LedgerExpression,C=LedgerCharts,{panel,table,facts,control,genePicker,geneButton}=V,e=C.escape,f=C.fmt;
  const names=["DESeq2","edgeR QLF","limma-voom"], fields=[["lfc","q"],["edge","edge_q"],["voom","voom_q"]];
  const zScores={"0.9":1.6448536269514722,"0.95":1.959963984540054,"0.99":2.5758293035489004};
  const labels={above:"Above +margin",below:"Below −margin",inside:"Inside the margin",overlaps:"Crosses a boundary",unassessed:"Unassessed"};
  function membership(g,alpha,magnitude,direction) {
    let bits=0;
    for (let i=0;i<fields.length;i++) {
      const [x,q]=fields[i],v=g[x];
      if(v===null||g[q]===null)return null;
      if(g[q]<=alpha && Math.abs(v)>=magnitude && (direction==="any"||(direction==="up"?v>0:v<0)))bits|=1<<i;
    }
    return bits;
  }
  const name=mask=>names.filter((_,i)=>mask&(1<<i)).join(" + ")||"None of the three";
  function intersections(ctx) {
    const s=ctx.state,alpha=Number(s.callAlpha??.05),magnitude=Number(s.callMagnitude??0),direction=s.callDirection||"any",selected=Number(s.callPattern??7);
    const groups=Array.from({length:8},()=>[]); let unavailable=0;
    for(const g of ctx.genes){const m=membership(g,alpha,magnitude,direction);if(m===null)unavailable++;else groups[m].push(g);}
    const chosen=groups[selected];
    const ranking=[7,3,5,6,1,2,4,0];
    return panel("Compare discovery calls",'<div class="toolbar">'+
      control("Adjusted p at most","callAlpha",[[.01,"0.01"],[.05,"0.05"],[.1,"0.10"]],alpha)+
      control("Minimum |log₂ FC|","callMagnitude",[[0,"0"],[.5,"0.5"],[1,"1"],[2,"2"]],magnitude)+
      control("Direction","callDirection",[["any","Either"],["up","Higher in target"],["down","Lower in target"]],direction)+'</div>'+
      facts([[ctx.genes.length-unavailable,"Common testable genes"],[groups[7].length,"Called by all three"],[groups[1].length+groups[2].length+groups[4].length,"Called by one"],[unavailable,"Missing a method result"]])+
      table(["Discovery set","DESeq2","edgeR QLF","limma-voom","Genes"],
        ranking.map(i=>[e(name(i)),...names.map((_,k)=>i&(1<<k)?"Yes":"—"),groups[i].length.toLocaleString()]),"Disjoint method intersections"))+
      '<div class="spacer">'+panel("Inspect a discovery set",'<div class="toolbar">'+control("Reported by","callPattern",ranking.map(i=>[i,name(i)]),selected)+'</div>'+
      table(["Gene","Stable ID","DESeq2 adjusted p","edgeR FDR","voom FDR"],chosen.slice(0,30).map(g=>[geneButton(g),e(g.gene),C.scientific(g.q),C.scientific(g.edge_q),C.scientific(g.voom_q)]),"Features in the selected set")+
      '<p class="note">Showing the first '+Math.min(chosen.length,30)+' of '+chosen.length+' in source order. The command-line export includes every ID. A shared call describes agreement between these fits.</p>')+'</div>';
  }
  function limits(g,z,margin){
    if(!Number.isFinite(g.lfc)||!Number.isFinite(g.se)||g.se<0)return null;
    const lo=g.lfc-z*g.se,hi=g.lfc+z*g.se;
    return {lo,hi,group:lo>margin?"above":hi< -margin?"below":lo>=-margin&&hi<=margin?"inside":"overlaps"};
  }
  function intervals(ctx){
    const s=ctx.state,conf=Number(s.waldConfidence??.95),margin=Number(s.waldMargin??.5),z=zScores[conf],value=limits(ctx.g,z,margin);
    const groups=Object.fromEntries(Object.keys(labels).map(k=>[k,0]));
    for(const g of ctx.genes)groups[limits(g,z,margin)?.group||"unassessed"]++;
    let graphic='<p>The selected estimate or standard error is unavailable.</p>';
    if(value) {
      const {lo,hi}=value,min=Math.min(lo,-margin,0)-.2,max=Math.max(hi,margin,0)+.2,px=x=>52+(x-min)/(max-min)*478;
      const units=ctx.g.symbol||ctx.g.gene;
      graphic=C.svg(590,125,'<rect x="'+px(-margin)+'" y="30" width="'+(px(margin)-px(-margin))+'" height="54" fill="#e5ebdf"/>'+
        '<path d="M'+px(0)+' 17V95" stroke="#7b8577" stroke-dasharray="4 4"/>'+
        '<path d="M'+px(lo)+' 57H'+px(hi)+' M'+px(lo)+' 48v18 M'+px(hi)+' 48v18" fill="none" stroke="#365f54" stroke-width="3"/>'+
        '<circle cx="'+px(ctx.g.lfc)+'" cy="57" r="6" fill="#b2592d"/>'+
        C.text(52,113,f(min,2),"middle")+C.text(295,113,"log₂ fold change","middle")+C.text(530,113,f(max,2),"middle"),"Pointwise Wald interval for "+units)+
        facts([[f(ctx.g.lfc,4),"Estimate"],[f(ctx.g.se,4),"Standard error"],[f(lo,4),"Lower bound"],[f(hi,4),"Upper bound"]])+
        '<p class="note">'+e(labels[value.group])+'. The shaded band is the selected effect-size margin around zero.</p>';
    }
    return genePicker(ctx)+panel("Pointwise Wald interval",'<div class="toolbar">'+
      control("Confidence","waldConfidence",[[.9,"90%"],[.95,"95%"],[.99,"99%"]],conf)+
      control("Log₂ margin","waldMargin",[[0,"0"],[.5,"±0.5"],[1,"±1"],[2,"±2"]],margin)+'</div>'+graphic)+
      '<div class="spacer">'+panel("Across the fitted features",table(["Interval position","Features"],
      Object.entries(groups).map(([key,n])=>[e(labels[key]),n.toLocaleString()]),"Effect interval positions")+
      '<p class="note">Each interval uses the DESeq2 Wald standard error and the chosen normal quantile. These pointwise intervals have no simultaneous coverage adjustment. Multiple-testing decisions use the adjusted p-values in the discovery sets.</p>')+'</div>';
  }
  return {membership,limits,intersections,intervals};
})();
