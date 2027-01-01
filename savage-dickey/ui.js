'use strict';
const $=id=>document.getElementById(id);
let report=null;
function fields(prefix,scale,mu){$(prefix==='p'?'priorFields':'postFields').innerHTML=`<label for="${prefix}family">Distribuzione</label><select id="${prefix}family"><option value="normal">Normale</option><option value="student">Student-t</option><option value="cauchy">Cauchy</option></select><div class="grid"><div><label for="${prefix}mu">Posizione / μ</label><input id="${prefix}mu" type="number" step="any" value="${mu}" required></div><div><label for="${prefix}scale">Scala / σ</label><input id="${prefix}scale" type="number" step="any" value="${scale}" required></div></div><div id="${prefix}dfbox" hidden><label for="${prefix}df">Gradi di libertà ν</label><input id="${prefix}df" type="number" step="any" value="5"></div>`;$(prefix+'family').addEventListener('change',()=>$(prefix+'dfbox').hidden=$(prefix+'family').value!=='student')}
fields('p',1,0);fields('q',.5,.3);
function num(id){let v=$(id).value;if(!v.trim()||!Number.isFinite(Number(v)))throw Error('Valore non valido: '+id);return Number(v)}
function dist(p){return SD.validate({family:$(p+'family').value,mu:num(p+'mu'),scale:num(p+'scale'),df:$(p+'family').value==='student'?num(p+'df'):null})}
function fmt(x){return Number.isFinite(x)?Number(x.toPrecision(6)).toString():String(x)}
function expfmt(x){if(x>700||x< -700)return '10^('+fmt(x/Math.LN10)+')';return fmt(Math.exp(x))}
function fmtLog(x){return fmt(x)}
function invalidate(){report=null;$('results').hidden=true;$('error').textContent=''}
$('form').addEventListener('input',invalidate);
function mode(){$('analytic').hidden=$('mode').value!=='analytic';$('mcmc').hidden=$('mode').value!=='mcmc';for(const id of ['qmu','qscale'])$(id).disabled=$('mode').value==='mcmc';invalidate()}
$('mode').onchange=mode;
$('file').onchange=async()=>{try{const f=$('file').files[0];if(!f)return;if(f.size>10000000)throw Error('File troppo grande (massimo 10 MB).');$('samples').value=await f.text();invalidate()}catch(e){invalidate();$('error').textContent=e.message}};
$('demo').onclick=()=>{let seed=123456;const u=()=>{seed=(1664525*seed+1013904223)>>>0;return (seed+.5)/4294967296};$('samples').value='theta\n'+Array.from({length:4000},()=>String(.3+.5*Math.sqrt(-2*Math.log(u()))*Math.cos(2*Math.PI*u()))).join('\n');$('col').value=1;$('bw').value='';invalidate()};
$('reset').onclick=()=>{$('form').reset();$('pdfbox').hidden=$('qdfbox').hidden=true;mode()};
function svgChart(element,series,lo,hi,ylo,yhi,xname,yname,marker=null){
 const W=900,H=320,L=84,R=24,T=32,B=53,X=x=>L+(x-lo)/(hi-lo)*(W-L-R),Y=y=>T+(yhi-y)/(yhi-ylo)*(H-T-B);
 let svg=`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" class="chart" role="img" aria-label="${yname} in funzione di ${xname}"><rect width="${W}" height="${H}" fill="white"/><g font-family="system-ui,sans-serif" font-size="12" fill="#40546d">`;
 for(let i=0;i<=5;i++){let x=lo+(hi-lo)*i/5,y=ylo+(yhi-ylo)*i/5;svg+=`<line x1="${L}" y1="${Y(y)}" x2="${W-R}" y2="${Y(y)}" stroke="#e0e6ef"/><text x="${L-8}" y="${Y(y)+4}" text-anchor="end">${fmt(y)}</text><text x="${X(x)}" y="${H-B+20}" text-anchor="middle">${fmt(xname==='log₂ scala relativa'?2**x:x)}</text>`}
 svg+=`<line x1="${L}" x2="${W-R}" y1="${H-B}" y2="${H-B}" stroke="#68798b"/><text x="${(L+W-R)/2}" y="${H-8}" text-anchor="middle">${xname==='log₂ scala relativa'?'Scala / scala originale (asse log₂)':xname}</text><text x="8" y="15">${yname}</text>`;
 if(marker!==null)svg+=`<line x1="${X(marker)}" x2="${X(marker)}" y1="${T}" y2="${H-B}" stroke="#64748b" stroke-dasharray="6 4"/>`;
 for(let i=0;i<series.length;i++){const s=series[i];let d='',start=true;for(const [x,y] of s.points){if(!Number.isFinite(y)){start=true;continue}d+=(start?'M':'L')+X(x)+' '+Y(y)+' ';start=false}svg+=`<path d="${d}" stroke="${s.color}" stroke-width="2.5" fill="none"/><line x1="${L+i*160}" x2="${L+24+i*160}" y1="13" y2="13" stroke="${s.color}" stroke-width="3"/><text x="${L+30+i*160}" y="17">${s.label}</text>`;if(s.point)svg+=`<circle cx="${X(s.point[0])}" cy="${Y(s.point[1])}" r="5" fill="${s.color}" stroke="white"/>`}
 svg+='</g></svg>';$(element).innerHTML=svg;return svg;
}
function table(headers,rows){return '<table><thead><tr>'+headers.map(x=>'<th>'+x+'</th>').join('')+'</tr></thead><tbody>'+rows.map(r=>'<tr>'+r.map(x=>'<td>'+x+'</td>').join('')+'</tr>').join('')+'</tbody></table>'}
function calculate(e){e?.preventDefault();invalidate();try{
 if(!$('assume').checked)throw Error('Conferma le condizioni di validità prima di calcolare.');
 const m=$('mode').value,theta=num('null'),pr=dist('p'),lp=SD.logpdf(theta,pr);let po,a,st,h,lq,postFn,warning=[];
 if(m==='analytic'){po=dist('q');postFn=x=>SD.logpdf(x,po);lq=postFn(theta)}
 else{const col=num('col');if(col<1||!Number.isInteger(col))throw Error('Colonna non valida.');a=SD.parseSamples($('samples').value,col);st=SD.stats(a);h=$('bw').value.trim()?num('bw'):st.h;if(!(h>0))throw Error('Bandwidth deve essere > 0.');postFn=x=>SD.kde(x,a,h);lq=postFn(theta);const near=a.filter(v=>Math.abs(v-theta)<=2*h).length;warning.push('KDE: '+a.length+' campioni; bandwidth '+fmt(h)+'; '+near+' campioni entro ±2 bandwidth dal nullo.');if(near<30||theta<st.min||theta>st.max)warning.push('Stima di coda fragile: pochi campioni vicini al nullo o nullo fuori dal range. Non utilizzare il BF come conclusivo.');warning.push('Autocorrelazione, convergenza e ESS MCMC devono essere verificati nel software di stima.')}
 const r=SD.bayes(lp,lq);$('bf01').textContent=expfmt(r.log01);$('bf10').textContent=expfmt(r.log10);$('log10').textContent=fmtLog(r.log10);$('dp').textContent=expfmt(lp);$('dq').textContent=expfmt(lq);$('interpret').textContent=Math.abs(r.log10)<1e-10?'Evidenza uguale per i due modelli.':'Rapporto delle verosimiglianze marginali: '+expfmt(Math.abs(r.log10))+' a favore di '+(r.log10>0?'H₁':'H₀')+' (condizionato alle assunzioni).';
 $('diagnostic').hidden=!warning.length;$('diagnostic').textContent=warning.join(' ');
 const lo=Math.min(pr.mu-4*pr.scale,po?po.mu-4*po.scale:st.q01-2*h,theta),hi=Math.max(pr.mu+4*pr.scale,po?po.mu+4*po.scale:st.q99+2*h,theta);
 if(!(hi>lo&&Number.isFinite(hi-lo)))throw Error('Intervallo grafico non rappresentabile.');
 const xs=Array.from({length:321},(_,i)=>lo+(hi-lo)*i/320);xs.push(theta,pr.mu,po?po.mu:st.mean);xs.sort((a,b)=>a-b);
 const series=[{label:'Prior',color:'#64748b',points:xs.map(x=>[x,Math.exp(SD.logpdf(x,pr))]),point:[theta,Math.exp(lp)]},{label:'Posterior',color:'#155ac9',points:xs.map(x=>[x,Math.exp(postFn(x))]),point:[theta,Math.exp(lq)]}];
 let ymax=Math.max(...series.flatMap(s=>s.points.map(p=>p[1])))*1.12;if(!(ymax>0&&Number.isFinite(ymax)))throw Error('Densità grafica non rappresentabile.');
 svgChart('density',series,lo,hi,0,ymax,'θ','Densità',theta);
 $('sensChart').innerHTML=$('sensTable').innerHTML='';$('bandBox').hidden=true;$('svgSens').disabled=true;
 let sensitivity=[],band=[];const multiples=Array.from({length:17},(_,i)=>2**(-2+i/4));
 if(m==='analytic'&&pr.family==='normal'&&po.family==='normal'&&po.scale<pr.scale){
 $('sensNote').textContent='Esatta sotto likelihood gaussiana ricostruita dalle due normali. La posizione della prior, i dati e il modello nullo restano fissi; la posterior viene ricalcolata per ogni scala.';
 sensitivity=multiples.map(mult=>({mult,log:SD.normalSensitivity(pr,po,theta,mult),ok:true}));
 }else if(m==='mcmc'){
 $('sensNote').textContent='Ripesamento per importanza della posterior originale (stessa famiglia e posizione della prior). BF₁₀ nuovo = BF₁₀ originale × media dei rapporti prior nuova/originale. ESS dei pesi non corregge l’autocorrelazione. Punti con ESS < max(20, 10% di N) o peso massimo > 10% sono esclusi dal grafico; anche ESS elevato non garantisce copertura delle code.';
 sensitivity=multiples.map(mult=>{const w=SD.reweight(a,pr,mult);return {mult,log:r.log10+w.logMean,ess:w.ess,max:w.maxWeight,ok:Number.isFinite(w.logMean)&&w.ess>=Math.max(20,.1*a.length)&&w.maxWeight<=.1}});
 $('bandBox').hidden=false;band=[.5,.75,1,1.5,2].map(mult=>({mult,h:h*mult,log:lp-SD.kde(theta,a,h*mult)}));$('bandTable').innerHTML=table(['Fattore','Bandwidth','BF₁₀'],band.map(b=>[fmt(b.mult),fmt(b.h),expfmt(b.log)]));
 }else $('sensNote').textContent='Non calcolabile in modo esatto con questa coppia parametrica. Per una sensibilità a likelihood fissa, usa i campioni MCMC del modello originale e il ripesamento, oppure riadatta il modello per ciascuna prior. Non viene mostrato un rapporto ottenuto mantenendo la posterior fissa.';
 if(sensitivity.length){const yy=sensitivity.filter(s=>s.ok).map(s=>s.log/Math.LN10);if(yy.length){let low=Math.min(0,...yy),high=Math.max(0,...yy);if(low===high){low=-1;high=1}svgChart('sensChart',[{label:'log₁₀(BF₁₀)',color:'#155ac9',points:sensitivity.map(s=>[Math.log2(s.mult),s.ok?s.log/Math.LN10:NaN])}],-2,2,low-.1*(high-low),high+.1*(high-low),'log₂ scala relativa','log₁₀(BF₁₀)',0);$('svgSens').disabled=false}
 $('sensTable').innerHTML=table(['Scala relativa','BF₁₀',...(m==='mcmc'?['ESS pesi','Max peso','Esito']:[])],sensitivity.map(s=>[fmt(s.mult),s.ok?expfmt(s.log):'—',...(m==='mcmc'?[fmt(s.ess),fmt(100*s.max)+'%',s.ok?'Stimabile':'Fragile']:[])]))}
 report={m,theta,pr,po,h,n:a?.length,r,sensitivity,band,warning};$('results').hidden=false;
 }catch(err){invalidate();$('error').textContent=err.message}}
$('form').addEventListener('submit',calculate);
function download(name,data,type){const u=URL.createObjectURL(new Blob([data],{type})),a=document.createElement('a');a.href=u;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(u),1000)}
function csvRow(x){return x.map(v=>'"'+String(v??'').replaceAll('"','""')+'"').join(',')}
$('csv').onclick=()=>{if(!report)return;const {m,theta,pr,po,h,n,r,sensitivity,band,warning}=report;let rows=[['metric','value'],['mode',m],['theta0',theta],...Object.entries(pr).map(([k,v])=>['prior_'+k,v]),...Object.entries(po||{}).map(([k,v])=>['posterior_'+k,v]),['bandwidth',h],['draws',n],['ln_prior_density',r.prior],['ln_posterior_density',r.post],['BF01',Math.exp(r.log01)],['BF10',Math.exp(r.log10)],['ln_BF10',r.log10],['warning',warning.join(' ')],[],['prior_scale_multiplier','ln_BF10','weight_ESS','max_weight','usable'],...sensitivity.map(s=>[s.mult,s.ok?s.log:'',s.ess,s.max,s.ok]),[],['bandwidth_multiplier','bandwidth','ln_BF10'],...band.map(b=>[b.mult,b.h,b.log])];download('savage-dickey-results.csv',rows.map(csvRow).join('\r\n'),'text/csv;charset=utf-8')};
for(const [btn,chart] of [['svg','density'],['svgSens','sensChart']])$(btn).onclick=()=>{const svg=$(chart).querySelector('svg');if(report&&svg)download('savage-dickey-'+chart+'.svg',new XMLSerializer().serializeToString(svg),'image/svg+xml')};
mode();
// Default example is illustrative; user must confirm model conditions.
