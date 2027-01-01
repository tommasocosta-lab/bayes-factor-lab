/* Bayes Factor Lab — Tommaso Costa, Università di Torino. */
(function(root){
'use strict';
const HALFLOG2PI=.5*Math.log(2*Math.PI);
function logGamma(z){
 const p=[676.5203681218851,-1259.1392167224028,771.3234287776531,-176.6150291621406,12.507343278686905,-.13857109526572012,9.984369578019572e-6,1.5056327351493116e-7];
 if(z<.5)return Math.log(Math.PI)-Math.log(Math.sin(Math.PI*z))-logGamma(1-z);
 z--;let x=.9999999999998099;for(let i=0;i<p.length;i++)x+=p[i]/(z+i+1);let t=z+p.length-.5;return HALFLOG2PI+(z+.5)*Math.log(t)-t+Math.log(x);
}
function validate(p){if(!['normal','student','cauchy'].includes(p.family)||!Number.isFinite(p.mu)||!Number.isFinite(p.scale)||p.scale<=0||p.family==='student'&&(!Number.isFinite(p.df)||p.df<=0||p.df>1e6))throw Error('Parametri della distribuzione non validi (scala > 0; 0 < df ≤ 10⁶).');return p}
function logpdf(x,p){const z=(x-p.mu)/p.scale,s=Math.log(p.scale);if(p.family==='normal')return -HALFLOG2PI-s-.5*z*z;if(p.family==='cauchy')return -Math.log(Math.PI)-s-Math.log1p(z*z);const v=p.df;return logGamma((v+1)/2)-logGamma(v/2)-.5*Math.log(v*Math.PI)-s-(v+1)/2*Math.log1p(z*z/v)}
function lse(a){let m=-Infinity;for(const x of a)m=Math.max(m,x);if(!Number.isFinite(m))return m;let s=0;for(const x of a)s+=Math.exp(x-m);return m+Math.log(s)}
function quantile(a,p){let i=(a.length-1)*p,j=Math.floor(i);return a[j]+(a[Math.min(j+1,a.length-1)]-a[j])*(i-j)}
function stats(a){if(a.length<20||a.some(x=>!Number.isFinite(x)))throw Error('Occorrono almeno 20 campioni finiti.');const sorted=a.slice().sort((x,y)=>x-y),mean=a.reduce((s,x)=>s+x,0)/a.length,sd=Math.sqrt(a.reduce((s,x)=>s+(x-mean)**2,0)/(a.length-1)),iqr=quantile(sorted,.75)-quantile(sorted,.25);if(!(sd>0&&Number.isFinite(sd)))throw Error('Campioni costanti o varianza non valida.');return {mean,sd,min:sorted[0],max:sorted.at(-1),q01:quantile(sorted,.01),q99:quantile(sorted,.99),h:.9*Math.min(sd,iqr>0?iqr/1.349:sd)*a.length**(-.2)}}
function kde(x,a,h){if(!(h>0&&Number.isFinite(h)))throw Error('Bandwidth non valida.');return lse(a.map(v=>-.5*((x-v)/h)**2))-Math.log(a.length)-Math.log(h)-HALFLOG2PI}
function bayes(logPrior,logPost){const log01=logPost-logPrior;if(!Number.isFinite(log01))throw Error('Densità non rappresentabili: verificare scale e distanza dal valore nullo.');return {log01,log10:-log01,prior:logPrior,post:logPost}}
function normalSensitivity(pr,po,theta,mult){
 const pp=1/pr.scale**2,qp=1/po.scale**2,prec=qp-pp;if(!(prec>0))throw Error('La posterior non implica una likelihood gaussiana propria (varianza posterior ≥ prior).');
 const score=po.mu*qp-pr.mu*pp,s=pr.scale*mult,p=1/s**2,v=1/(prec+p),m=v*(score+pr.mu*p);
 return bayes(logpdf(theta,{...pr,scale:s}),logpdf(theta,{family:'normal',mu:m,scale:Math.sqrt(v)})).log10;
}
function reweight(a,pr,mult){const alt={...pr,scale:pr.scale*mult},lw=a.map(x=>logpdf(x,alt)-logpdf(x,pr));const sum=lse(lw);let ess=Math.exp(2*sum-lse(lw.map(x=>2*x))),max=-Infinity;for(const x of lw)max=Math.max(max,x);return {logMean:sum-Math.log(a.length),ess:Math.min(a.length,ess),maxWeight:Math.exp(max-sum)}}
function parseSamples(s,col=1){const rows=s.trim().split(/\r?\n/).filter(x=>x.trim());if(!rows.length)throw Error('Importa i campioni.');const delim=rows[0].includes(',')?',':rows[0].includes(';')?';':rows[0].includes('\t')?'\t':null;
 const number=/^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$/;
 const split=row=>(delim?row.split(delim):row.trim().split(/\s+/)).map(v=>v.trim().replace(/^"([^"]*)"$/,'$1'));
 let out=[];for(let i=0;i<rows.length;i++){let cells=split(rows[i]);if(!delim&&col===1&&cells.length>1&&cells.every(x=>number.test(x))){out.push(...cells.map(Number));continue}let cell=cells[col-1];if(i===0&&cell&&!number.test(cell)&&/[a-zA-Z_]/.test(cell)&&!/^[-+]?(?:nan|inf(?:inity)?)$/i.test(cell))continue;if(!cell||!number.test(cell)||!Number.isFinite(Number(cell)))throw Error('Valore mancante/non numerico alla riga '+(i+1)+', colonna '+col+'.');out.push(Number(cell));}
 if(out.length>50000)throw Error('Massimo 50.000 campioni per mantenere l’interfaccia reattiva.');return out;
}
const api={validate,logpdf,lse,stats,kde,bayes,normalSensitivity,reweight,parseSamples};
if(typeof module!=='undefined')module.exports=api;else root.SD=api;
})(typeof globalThis!=='undefined'?globalThis:this);
