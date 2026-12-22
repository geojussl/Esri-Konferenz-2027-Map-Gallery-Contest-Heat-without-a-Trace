'use strict';
const $=id=>document.getElementById(id),fmt=(x,n=0)=>Number(x).toLocaleString('en-US',{maximumFractionDigits:n}),days=daily.slice(1),names=['Surface MHW','Seafloor MHW','Seafloor hypoxia','Double stress','Without surface MHW¹','Longest double stress','Max. MHW intensity','Water depth'],units=names.map((_,i)=>i<6?'days':i==6?'°C':'m'),W=671,H=693,N=W*H,colors=['#F8A964','#7373FF','#C1C1FF'],pal=['#38333A #98593C #D78148 #F8A964 #FFE1B8','#303145 #484898 #7373FF #AAAAFF #E3E3FF','#2E3040 #515775 #838AC4 #D6D9FF'],series=['Surface MHW','Double stress','Without surface MHW'],can=$('view'),chart=$('chart'),nav=[...document.querySelectorAll('nav button')],dpr=Math.min(2,devicePixelRatio||1);
let data,layer=5,swipe=false,zoom=1,dx=0,dy=0,focusCell=462*W+278,tab=0,dep=2,cache={},timer,rect;
const max=i=>i<6?365:i===6?16:400,palette=i=>pal[i<2||i===6?0:i===7?2:1].split(' '),cell=(k,j)=>data[k*N+j],ok=Number.isFinite;
function dims(c){let w=c.clientWidth,h=c.clientHeight;if(c.width!==Math.round(w*dpr)||c.height!==Math.round(h*dpr)){c.width=Math.round(w*dpr);c.height=Math.round(h*dpr)}let ctx=c.getContext('2d');ctx.setTransform(dpr,0,0,dpr,0,0);ctx.clearRect(0,0,w,h);return [ctx,w,h]}
function raster(k){
 if(cache[k])return cache[k];
 let c=document.createElement('canvas');c.width=W;c.height=H;let ctx=c.getContext('2d'),im=ctx.createImageData(W,H),rgb=palette(k).map(s=>s.slice(1).match(/../g).map(v=>parseInt(v,16)));
 let lut=Array.from({length:1001},(_,n)=>{let f=n*(rgb.length-1)/1000,l=Math.min(rgb.length-2,Math.floor(f));return rgb[l].map((v,b)=>v+(rgb[l+1][b]-v)*(f-l))});
 for(let j=0;j<N;j++){if(!ok(cell(1,j)))continue;let v=cell(k,j),a=ok(v)?lut[Math.max(0,Math.min(1000,Math.round(v/max(k)*1000)))]:((j%W+Math.floor(j/W))%9<3?[117,117,127]:[59,60,70]);im.data.set(a,j*4);im.data[4*j+3]=255}
 ctx.putImageData(im,0,0);return cache[k]=c
}
function draw(){
 if(!data||tab)return;
 let [c,w,h]=dims(can),s=Math.min((w-10)/W,(h-12)/H)*zoom,x=(w-W*s)/2+dx,y=(h-H*s)/2+dy,t=w*$('split').value/100;rect={s,x,y};
 function paint(k,left,right){c.save();c.beginPath();c.rect(left,0,right-left,h);c.clip();c.globalAlpha=$('alpha').value/100;c.imageSmoothingEnabled=false;c.drawImage(raster(k),x,y,W*s,H*s);c.restore()}
 if(swipe){paint(0,0,t);paint(1,t,w);$('slide').style.left=t+'px'}else paint(layer,0,w);
 c.fillStyle='#abaab4';c.textAlign='center';c.font=(w<480?10:13)+'px system-ui';
 for(let [a,b,n] of [[151,353,'S W E D E N'],[498,230,'F I N L A N D'],[501,433,'ESTONIA'],[500,521,'LATVIA'],[350,678,'POLAND']])c.fillText(n,x+a*s,y+b*s);
 c.strokeStyle='#fff';c.lineWidth=2;c.shadowBlur=2;c.shadowColor='black';c.beginPath();c.arc(x+(focusCell%W+.5)*s,y+(Math.floor(focusCell/W)+.5)*s,8,0,7);c.stroke();c.shadowBlur=0;
 let km=[100,50,20,10].find(d=>d*s/2<=w*.25)||10,len=km*s/2,end=w-32;c.fillStyle='#eeeef4';c.fillRect(end-len,h-20,len,2);c.fillText(km+' km',end-len/2,h-27);
}
function geo(j){
 const X=(j%W)*2000-233000,Y=7355000-Math.floor(j/W)*2000,a=6378137,e=.00669437999,k=.9996,u=Y/(k*a*(1-e/4-3*e**2/64-5*e**3/256)),q=(1-Math.sqrt(1-e))/(1+Math.sqrt(1-e)),p=u+(1.5*q-27*q**3/32)*Math.sin(2*u)+(21*q*q/16-55*q**4/32)*Math.sin(4*u)+151*q**3/96*Math.sin(6*u)+1097*q**4/512*Math.sin(8*u),n=a/Math.sqrt(1-e*Math.sin(p)**2),r=n*(1-e)/(1-e*Math.sin(p)**2),T=Math.tan(p)**2,E=e/(1-e),C=E*Math.cos(p)**2,D=(X-500000)/(n*k);
 return [(p-n*Math.tan(p)/r*(D**2/2-(5+3*T+10*C-4*C*C-9*E)*D**4/24+(61+90*T+298*C+45*T*T-252*E-3*C*C)*D**6/720))*180/Math.PI,21+(D-(1+2*T+C)*D**3/6+(5-2*C+28*T-3*C*C+8*E+24*T*T)*D**5/120)/Math.cos(p)*180/Math.PI]
}
function update(){
 $('layer').value=layer;$('layer').disabled=swipe;$('pair').hidden=$('slide').hidden=!swipe;$('compare').textContent=swipe?'Single layer':'⇆ Compare';
 let k=swipe?0:layer;
 const hasGap=swipe||[0,4,6,7].includes(k);
 $('legend').innerHTML='<strong>'+(swipe?'Surface / Seafloor':names[k])+'</strong><span>0</span><div class=scale style="background:linear-gradient(90deg,'+palette(k).join(',')+')"></div><span>'+max(k)+' '+units[k]+'</span>'+(hasGap?'<small><i class=hatch></i>No data</small>':'');
 $('coverage').textContent=swipe||k===0?'Surface MHW covers 93,604 of 93,921 cells. Hatching marks the remaining 317 cells without a valid surface value.':k===4?'This comparison requires daily overlap data. The original northern comparison mask remains incomplete.':k===7?'Depth is unavailable in hatched cells. The depth profile uses a separate regional table.':k===6?'Hatching marks cells without a recorded maximum heatwave anomaly.':'Annual map · UTM 34N. Select a metric above to switch layers.';
 let [lat,lon]=geo(focusCell);$('coords').textContent=lat.toFixed(2)+'°N  '+lon.toFixed(2)+'°E';
 $('values').innerHTML=names.map((name,i)=>{let v=cell(i,focusCell);return '<div class=cellrow style="color:'+((swipe?i<2:i===layer)?'#F8A964':'inherit')+'"><span>'+name+'</span><strong>'+(ok(v)?fmt(v,2)+' '+units[i]:'—')+'</strong></div>'}).join('')+'<small>¹ Double-stress days without surface MHW.</small>';
 document.querySelectorAll('.cellrow').forEach((el,i)=>el.onclick=()=>{layer=i;swipe=false;update()});draw()
}
const moveZoom=f=>{let old=zoom;zoom=Math.min(10,Math.max(1,zoom*f));dx*=zoom/old;dy*=zoom/old;if(zoom===1)dx=dy=0;draw()};
$('plus').onclick=()=>moveZoom(1.4);$('minus').onclick=()=>moveZoom(1/1.4);$('reset').onclick=()=>moveZoom(0);
$('layer').innerHTML=names.map((n,i)=>'<option value="'+i+'">'+n+'</option>').join('');$('layer').onchange=e=>{layer=+e.target.value;update()};$('compare').onclick=()=>{swipe=!swipe;update()};$('split').oninput=$('alpha').oninput=draw;
let drag;
can.onpointerdown=e=>{can.setPointerCapture(e.pointerId);drag=[e.clientX,e.clientY,dx,dy]};
can.onpointermove=e=>{if(!drag)return;dx=drag[2]+e.clientX-drag[0];dy=drag[3]+e.clientY-drag[1];draw()};
can.onpointercancel=()=>drag=null;
can.onpointerup=e=>{if(!drag)return;let click=Math.hypot(e.clientX-drag[0],e.clientY-drag[1])<5;drag=null;if(!click||!rect)return;let x=Math.floor((e.offsetX-rect.x)/rect.s),y=Math.floor((e.offsetY-rect.y)/rect.s),j=y*W+x;if(x<0||x>=W||!ok(cell(1,j))){$('hint').textContent='Outside the grid. Previous cell retained.';return}focusCell=j;$('hint').textContent='Annual values · 2 km grid';update()};
let handle=$('slide').firstElementChild;handle.onpointerdown=e=>handle.setPointerCapture(e.pointerId);handle.onpointermove=e=>{if(handle.hasPointerCapture(e.pointerId)){$('split').value=(e.clientX-can.getBoundingClientRect().left)/can.clientWidth*100;draw()}};
function csv(name,rows){const url=URL.createObjectURL(new Blob([rows.map(r=>r.join(',')).join('\n')],{type:'text/csv'})),a=document.createElement('a');a.href=url;a.download='Baltic_2025_'+name+'.csv';a.click();setTimeout(()=>URL.revokeObjectURL(url),2000)}
function cells(all){if(!data)return;let rows=[['UTM34N_E','UTM34N_N','surface_days','bottom_days','hypoxia_days','compound_days','compound_without_surface_days','longest_compound_days','max_anomaly_C','depth_m']];for(let j=0;j<N;j++)if((all||j===focusCell)&&ok(cell(1,j)))rows.push([j%W*2000-233000,7355000-Math.floor(j/W)*2000,...names.map((_,k)=>ok(cell(k,j))?cell(k,j):'')]);csv(all?'grid':'cell',rows)}
$('savegrid').onclick=()=>cells(true);$('savecell').onclick=()=>cells(false);$('saveyear').onclick=()=>csv('daily',daily);$('savedepth').onclick=()=>csv('depth',depth);
function key(i,label){return '<span class=key style="background:'+colors[i]+'"></span>'+label}
function timeline(){
 let j=+$('day').value; $('date').textContent=new Date(days[j][0]+'T00:00:00').toLocaleDateString('en-GB',{day:'numeric',month:'long',year:'numeric'});
 $('metrics').innerHTML=series.map((n,k)=>'<div><span class=statname>'+key(k,n)+'</span><div class=metric><span>'+fmt(days[j][k+1])+'</span><small>km²</small></div></div>').join('');
 let [c,w]=dims(chart),x=i=>52+i*(w-65)/364;c.font='12px system-ui';c.fillStyle='#c1c1cb';
 for(let i=0;i<365;i++)if(days[i][0].endsWith('-01')&&(w>550||new Date(days[i][0]).getUTCMonth()%2===0))c.fillText(new Date(days[i][0]).toLocaleDateString('en',{month:'short',timeZone:'UTC'}),x(i),293);
 for(let k=0;k<3;k++){
 let base=k?265:130,top=k?50000:350000,y=i=>base-110*days[i][k+1]/top;
 if(k<2)for(let f of [0,.5,1]){c.fillStyle='#c1c1cb';c.fillText(f?top*f/1000+'k':'0',7,base-f*110+4);c.fillStyle='#3a3b46';c.fillRect(52,base-f*110,w-65,1)}
 c.beginPath();for(let i=0;i<365;i++)c.lineTo(x(i),y(i));c.strokeStyle=colors[k];c.lineWidth=1.6;c.stroke();c.lineTo(x(364),base);c.lineTo(x(0),base);c.fillStyle=colors[k]+'40';c.fill();c.fillStyle=colors[k];c.beginPath();c.arc(x(j),y(j),4,0,7);c.fill()
 }c.fillStyle='#ffffffaa';c.fillRect(x(j),10,1,260)
}
function stop(){clearInterval(timer);timer=null;$('play').textContent='▶ Play year'}
function play(){if(timer){stop();return}if(+$('day').value===364)$('day').value=0;timeline();$('play').textContent='Ⅱ Pause';timer=setInterval(()=>{$('day').value=+$('day').value+1;timeline();if(+$('day').value>=364)stop()},+$('speed').value)}
$('day').oninput=()=>{stop();timeline()};$('play').onclick=play;$('speed').onchange=()=>{if(timer){stop();play()}};
chart.onpointermove=e=>{if(timer)return;$('day').value=Math.round((e.offsetX-52)*364/(chart.clientWidth-65));timeline()};chart.onpointerdown=e=>{stop();chart.onpointermove(e)};
['peak','quiet'].forEach((id,k)=>$(id).onclick=()=>{stop();$('day').value=days.reduce((a,r,i)=>+r[k+2]>+days[a][k+2]?i:a,0);timeline()});
function share(){
 let a=$('from').value,b=$('to').value;if(!a||!b||a>b||a<'2025-01-01'||b>'2025-12-31'){$('share').textContent='Select an ordered range within 2025.';return}
 let rows=days.filter(r=>r[0]>=a&&r[0]<=b&&+r[6]>0&&+r[6]===+r[5]),sum=k=>rows.reduce((s,r)=>s+Number(r[k]),0),x=sum(3),y=sum(2);
 $('share').innerHTML='<span class="metric highlight">'+(y?(100*x/y).toFixed(1)+'%':'—')+'</span> &nbsp; '+fmt(x)+' of '+fmt(y)+' km²·days · '+rows.length+' days'
}
$('from').onchange=$('to').onchange=share;for(let id of ['summer','all'])$(id).onclick=()=>{$('from').value=id==='all'?'2025-01-01':'2025-05-01';$('to').value=id==='all'?'2025-12-31':'2025-08-31';share()};
function profile(){
 let mode=$('mode').selectedIndex,cols=[[2,3],[5,6],[4],[7]][mode],unit=mode===3?'%':' days',cap=mode===3?100:365,labels=['','','Surface MHW','Seafloor MHW','Hypoxia','Double stress','Without surface MHW','Without surface MHW'];
 $('keys').innerHTML=cols.map((k,i)=>key(i,labels[k])).join(' &nbsp; ')+' · 0–'+cap+unit;
 $('bars').innerHTML=depth.slice(1).map((r,j)=>'<div class="depthrow '+(dep===j?'active':'')+'" role=button tabindex=0><span>'+r[0]+'</span><div>'+cols.map((k,i)=>{let pct=100*r[k]/cap;return '<div class=track><i style="width:'+pct+'%;background:'+colors[i]+'"></i><b style="left:'+pct+'%">'+fmt(r[k],+r[k]<.1?3:1)+'</b></div>'}).join('')+'</div></div>').join('');
 document.querySelectorAll('.depthrow').forEach((el,j)=>{el.onclick=()=>{dep=j;profile()};el.onkeydown=e=>{if(e.key==='Enter')el.click()}});
 let r=depth[dep+1];$('detail').innerHTML='<h3>'+r[0]+' · '+fmt(r[1])+' km²</h3><p class=pad>Seafloor heatwaves averaged <strong>'+fmt(r[3],1)+' days</strong>, compared with '+fmt(r[2],1)+' at the surface. Of double-stress area-days in this depth class, <strong class=highlight>'+fmt(r[7],1)+'%</strong> occurred without a simultaneous surface heatwave.</p>'
}
$('mode').onchange=profile;
function show(k){stop();tab=k;['atlas','year','profile'].forEach((id,i)=>{$(id).hidden=i!==k;nav[i].classList.toggle('on',i===k)});if(!k)draw();else if(k===1){timeline();share()}else profile()}
nav.slice(0,3).forEach((el,k)=>el.onclick=()=>show(k));$('go').onclick=()=>{show(1);window.scrollTo(0,0)};$('info').onclick=()=>{$('help').showModal();stop()};$('closeHelp').onclick=()=>$('help').close();
if(typeof ResizeObserver!=='undefined')new ResizeObserver(()=>draw()).observe(can);
window.onresize=()=>tab===1?timeline():draw();
async function init(){
 let stream=new Blob([Uint8Array.from(atob(packed),c=>c.charCodeAt(0))]).stream().pipeThrough(new DecompressionStream('gzip'));data=new Float32Array(await new Response(stream).arrayBuffer());if(data.length!==N*8)throw Error('Raster size');update()
}
init().catch(e=>{$('hint').textContent='Map data could not load. Use a current browser.';console.error(e)});
