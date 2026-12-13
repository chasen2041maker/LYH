const fs = require('fs'), path = require('path'), sharp=require('sharp');
const base=path.resolve(__dirname,'..'), dest=path.resolve(process.argv[2] || path.join(base,'build'));
const target=path.join(dest,'SVG'), folder=path.join(base,'data');
// Original PNGs used to compose the manuscript are embedded once in each archived SVG.
const sources={3:'2',6:'4',7:'S3',8:'S2',9:'S4',10:'S5',11:'5',12:'S6',13:'S7',14:'S8'};
fs.mkdirSync(target,{recursive:true});
const read=k=>{
 const [s,...u]=fs.readFileSync(path.join(folder,k+'.csv'),'utf8').replace(/^\uFEFF/,'').trim().split(/\r?\n/);
 const h=s.split(',');
 return u.map(l=>{const t=l.split(',');if(t.length!==h.length)throw Error(k);return Object.fromEntries(h.map((x,j)=>[x,t[j]]))})
}
const group=['N','S','SF','D','F','P'], libs=['N','D','F'];
const names={N:'control',S:'Sintilimab',SF:'Sintilimab+IN10018',D:'D-1553+Sintilimab',F:'Sintilimab+D-1553+IN10018',P:'Sintilimab+D-1553+Prednisolone'};
const colors={N:'#737F86',S:'#795395',SF:'#267BAC',D:'#23805D',F:'#DB671E',P:'#BF455C'};
const ink='#162B37', soft='#526673', tint='#E0E8EB', hot='#0D5A64';
const MM=read('measurements').filter(r=>r.day==='56'),H=read('histology'),FL=read('flow_P1'),WT=read('weight_summary'),SUM=read('summary').filter(r=>r.day==='56'),C=read('comparisons').filter(r=>r.day==='56'),my=read('myeloid_0804'),CC=read('cellchat_display');
let buffer='',defs='',view=0,inputs=new Set();
function reset(){buffer='';defs='';inputs=new Set();view=0}
function line(x,y,u,v,c=tint,w=1.5){buffer+='<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" stroke="'+c+'" stroke-width="'+w+'"/>'}
function box(x,y,w,h,c){buffer+='<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" fill="'+c+'"/>'}
function dot(x,y,r,c,edge='none',th=0){buffer+='<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+c+'" stroke="'+edge+'" stroke-width="'+th+'"/>'}
function tx(x,y,t,size=21,b=400,c=ink,align='start'){buffer+='<text x="'+x+'" y="'+y+'" fill="'+c+'" font-family="Arial, sans-serif" font-size="'+size+'" font-weight="'+b+'" text-anchor="'+align+'">'+String(t).replace(/&/g,'&amp;').replace(/</g,'&lt;')+'</text>'}
function title(x,y,ab,t,size=25){tx(x,y,ab,29,700,hot);tx(x+39,y,t,size,700)}
function chart(k,src,x,y,w,extra=''){
  let [u,v,width,height]=src,[tw,th]=({3:[1390,1215],6:[1390,919],7:[1390,919],8:[1390,919],9:[1390,966],10:[1390,1081],11:[1390,1035],12:[1390,1147],13:[1373,1300],14:[1390,1265]})[k];
  if(!inputs.has(k)){
    const plate=fs.readFileSync(path.join(base,'figures','Fig'+sources[k]+'.svg'),'utf8');
    const ref=plate.split('data:image/png;base64,')[1].split('"')[0];
    defs+='<image id="source'+k+'" width="'+tw+'" height="'+th+'" preserveAspectRatio="none" xlink:href="data:image/png;base64,'+ref+'"/>'; inputs.add(k)
  }
  const id='crop'+(++view),r=w/width;
  defs+='<clipPath id="'+id+'"><path clip-rule="evenodd" d="M'+u+' '+v+'h'+width+'v'+height+'h-'+width+'Z '+extra+'"/></clipPath>';
  buffer+='<g transform="translate('+x+' '+y+') scale('+r+') translate('+(-u)+' '+(-v)+')" clip-path="url(#'+id+')"><use xlink:href="#source'+k+'"/></g>';
  return height*r;
}
function key(y,ids=libs,shape='circle',suffix=[]){
 let starts=ids.length===2?[304,644]:ids.length===6?[30,348,745,30,348,745]:[85,369,772];
 ids.forEach((g,i)=>{let x=starts[i],yy=y+Math.floor(i/3)*38;
 if(shape=='symbols' && g=='D')box(x-8,yy-15,16,16,colors[g]);
 else if(shape=='symbols' && g=='F')buffer+='<path d="M'+x+' '+(yy-17)+'l10 18h-20z" fill="'+colors[g]+'"/>';
 else dot(x,yy-7,8,colors[g]);
 tx(x+18,yy,names[g]+(suffix[i]||''),21,500);
 })
}
async function save(stem,height,ids=group){
 for(let g of ids){if(!buffer.includes('>'+names[g]+'<')&&!buffer.includes('>'+names[g]+' ('))throw Error('missing '+stem+g)}
 const svg='<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="1200" height="'+height+'" viewBox="0 0 1200 '+height+'"><defs>'+defs+'</defs><rect width="1200" height="'+height+'" fill="white"/>'+buffer+'</svg>';
 fs.writeFileSync(path.join(target,stem+'.svg'),svg);
 for (const [mul,loc] of [[2.5,path.join(dest,'PNG')]]){
   fs.mkdirSync(loc,{recursive:true});
   await sharp(Buffer.from(svg),{density:72*mul,unlimited:true}).png().toFile(path.join(loc,stem+'.png'));
 }
 console.log(stem,height);
}
function values(k,g){
 if(k==='total'||k==='inflammation')return H.filter(r=>r.group===g).map(r=>+r[k])
 if(k.includes('_')){const [o,a,b]=k.split('_');return FL.filter(r=>r.organ===o&&r.group===g).map(r=>100*r[a]/r[b])}
 return MM.filter(r=>r.group===g&&r.endpoint===k).map(r=>+r.value)
}
function fmtp(v){return v<.0001?'P < 0.0001':v<.001?'P = '+v.toFixed(5):v<.01?'P = '+v.toFixed(4):'P = '+v.toFixed(3)}
function strip(y,rows,step=60,off=0){
 const from=386,gap=60,w=(1173-from-gap*(rows.length-1))/rows.length,ystart=y+83,baseline=ystart+step*5.61;
 const hist=rows[0][0]==='total';
 tx(12,y+4,'Treatment',23,700);
 for(let j=0;j<6;j++){
   let yy=ystart+step*j,g=group[j];if(j===3||j===4)box(3,yy-step/2.06,1194,step*.97,j==3?'#F1F7F4':'#FEF4EC');
   box(9,yy-11,6,22,colors[g]);tx(27,yy+7,names[g],21,500);
 }
 rows.forEach(([k,name,max,jumps],i)=>{
    let x=from+i*(w+gap);let xx=v=>x+w*v/max;
    tx(x-4,y+4,String.fromCharCode(65+i+off),26,700,hot);
    tx(x+w/2+9,y+4,name,rows.length===3?20:23,700,ink,'middle');
    let p=+C.find(r=>r.endpoint===k&&r.A==='D'&&r.B==='F').P_Holm;
    tx(x+w/2+9,y+33,fmtp(p),19,400,soft,'middle');
    for(let t=0;t<=jumps;t++){
      let v=t*max/jumps;
      line(xx(v),ystart-step*.45,xx(v),baseline,'#D6E0E4',1.25);tx(xx(v),baseline+26,v,18,400,soft,'middle');
    }
    line(x,baseline,x+w,baseline,soft,1.8);
    group.forEach((g,j)=>{
       let a=values(k,g),yy=ystart+step*j, r=SUM.find(t=>t.group==g&&t.endpoint===k);
       if(!r||a.length!=+r.n||Math.max(...a)>max||Math.min(...a)<0)throw Error('bounds '+k+' '+g+' '+a);
       if(Math.abs(a.reduce((m,z)=>m+z,0)/a.length-(+r.mean))>1e-6)throw Error('mismatch '+k);
       let cen=hist?+r.median:+r.mean,lo=hist?+r.Q1:cen-(+r.SEM),hi=hist?+r.Q3:cen+(+r.SEM);
       const pos=[],rad=hist?4.6:(a.length===8?4.25:5.05);
       a.slice().sort((x,y)=>x-y).forEach(v=>{
          let ix=xx(v),jitter=0;
          for(const dy of [0,-11,11,-22,22,-33,33,-44,44]){
             if(!pos.some(([c,d])=>Math.hypot(c-ix,d-dy)<2*rad-.01)){jitter=dy;break}
          }
          if(Math.abs(jitter)>step/2-2&&hist)throw Error('stack '+k);
          pos.push([ix,jitter]);
       });
       let yr=yy+(hist?0:-step*.135);
       const meanY=hist?yy+step*.37:yy+step*.33;
       if(hist){ // Same-score observations stack symmetrically above the median bar.
         for(const v of new Set(a)){const n=a.filter(d=>d===v).length;for(let b=0;b<n;b++)dot(xx(v),yy-7+9.4*(b-(n-1)/2),4.7,colors[g],'#fff',.8)}
       }else{
         let vmin=Math.min(...pos.map(t=>t[1])),vmax=Math.max(...pos.map(t=>t[1])),factor=Math.min(1,(step*.43)/(vmax-vmin||1));
         for(let [ix,dy] of pos)dot(ix,yr+(dy-(vmin+vmax)/2)*factor,Math.min(rad,5.25*factor+.2),colors[g],'#fff',.9)
       }
       line(xx(lo),meanY,xx(hi),meanY,ink,2.6);
       for(const v of [lo,hi])line(xx(v),meanY-4,xx(v),meanY+4,ink,2.1);
       let cx=xx(cen);buffer+='<path d="M'+cx+' '+(meanY-5.7)+'l5.7 5.7 -5.7 5.7 -5.7 -5.7z" fill="'+ink+'"/>';
    });
 });
 return baseline+42;
}

function peaks(o){
  const p2=o==7, sx=p2?[135,597,1060]:[117,573,1029],w=p2?313:345,a=p2?107:110, b=p2?439:437;
  const subjects=p2?['GZMB','IFN-γ','TNF-α']:['CD3','CD4','CD8'];
  const scale=265/w;
  tx(12,32,'Treatment',23,700);
  for(let j=0;j<6;j++){
     let yy=50+scale*((p2?136:139)-a+(p2?43.3:44.8)*j);
     box(9,yy-10,6,20,colors[group[j]]);tx(27,yy+7,names[group[j]],21,500)
  }
  subjects.forEach((h,j)=>{
    let xx=353+j*286;
    title(xx,34,'ABC'[j],h,23);
    chart(o,[sx[j],a,w,b-a],xx,50,265);
  })
}
async function core(){
 reset();let end=strip(32,[['ALT','ALT (U/L)',80,4],['AST','AST (U/L)',160,4]],67);
 await save('Fig1',Math.ceil(end));
 reset();title(5,30,'A','H&E, 200×');
 group.forEach((g,i)=>{
    let x=8+(i%3)*399,y=68+Math.floor(i/3)*262;
    let sx=[83,509,934][i%3],sy=i<3?124:398;
    tx(x+193,y-8,names[g],21,600,ink,'middle');
    chart(3,[sx,sy,406,236],x+2,y,384)
 });
 end=strip(608,[['total','Total score',4,4],['inflammation','Lobular inflammation',3,3]],66,1);
 await save('Fig2',Math.ceil(end));
 reset();
 const half=strip(34,[['IFNg','IFN-γ (pg/mL)',1200,3],['CXCL10','CXCL10 (pg/mL)',750,3],['IL6','IL-6 (pg/mL)',240,3]],54);
 line(5,half+6,1195,half+6);
 end=strip(half+49,[['TNFa','TNF-α (pg/mL)',1200,3],['MDA','MDA (nmol/mL)',30,3],['SOD','SOD (ng/mL)',180,3]],54,3);
 await save('Fig3',Math.ceil(end));
 for(const [k,p,m] of [[6,'liver',[[100,4],[20,4],[24,4]]],[8,'spleen',[[60,3],[75,3],[60,3]]]]){
    reset();peaks(k);
    line(4,321,1195,321);
    end=strip(365,['CD3_CD45','CD4_CD3','CD8_CD3'].map((e,j)=>[p+'_'+e,e.replace('_',' / ')+' (%)',...m[j]]),51,3);
    await save(k==6?'Fig4':'FigS2',Math.ceil(end));
 }
 reset();peaks(7);line(5,349,1195,349);
 title(12,392,'D','GZMB',23);title(420,392,'E','IFN-γ',23);title(820,392,'F','TNF-α',23);
 chart(7,[55,529,1325,275],9,403,1182);
 group.forEach((g,i)=>{
    for(let j=0;j<3;j++){
        const x=9+( [165.5,628.5,1091.5][j]+(50.55*i)-55)*1182/1325;
        box(x-14,658,28,8,colors[g]);
        tx(x,688,i==3?'3':'4',19,400,soft,'middle');
    }
 });
 tx(58,688,'n',20,500,soft);
 key(742,group);
 await save('FigS3',810);
 reset();
 ['female','male'].forEach((sex,j)=>{
    const x=85+597*j,y=76,w=480,h=348;
    title(x-70,32,j?'B':'A',j?'Male':'Female');
    const X=i=>x+w*i/56,Y=m=>y+(34-m)/20*h;
    for(let tick=14;tick<=34;tick+=4){let ty=Y(tick);line(x,ty,x+w,ty);tx(x-13,ty+7,tick,19,400,soft,'end')}
    for(let t=0;t<=56;t+=7){let u=X(t);line(u,y+h,u,y+h+6,soft);tx(u,y+h+28,t,19,400,soft,'middle')}
    line(x,y,x,y+h,ink,2);line(x,y+h,x+w,y+h,ink,2);
    buffer+='<g transform="translate('+(x-56)+' 245) rotate(-90)">';tx(0,0,'Body weight (g)',22,500,ink,'middle');buffer+='</g>';
    tx(x+w/2,y+h+62,'Study day',22,500,ink,'middle');
    for(let g of group){
      const vals=WT.filter(r=>r.sex===sex&&r.group===g).sort((a,b)=>a.day-b.day);
      if(vals.length!==19)throw Error('weight');
      const pairs=vals.map(r=>X(+r.day)+','+Y(+r.mean));
      buffer+='<polyline points="'+pairs.join(' ')+'" fill="none" stroke="'+colors[g]+'" stroke-width="3"/>';
      vals.forEach(r=>{let a=X(+r.day),b=Y(+r.mean),e=h*r.sem/20;line(a,b-e,a,b+e,colors[g],1.8);for(const delta of [-1,1])line(a-4,b+delta*e,a+4,b+delta*e,colors[g]);dot(a,b,4,colors[g])});
    }
 });
 key(550,group);await save('FigS1',610);
}

function matrix(type,y,step){
 const mhc=type==='MHC-I';
 const data=CC.filter(r=>r.pathway===type);
 const X=284,W=302;
 const order=mhc?data:[1,5,3,6,4,0,2].map(i=>data[i]);
 const cb={'Macrophage_DC':'Macrophage / DC','Prolif. cell':'Proliferating cell','Endothelial cell':'Endothelial cell'};
 tx(12,y,'Sender',22,700);
 libs.forEach((g,j)=>{let x=X+W*j;tx(x+W/2,y,names[g],20,600,ink,'middle');box(x+2,y+13,W-4,5,colors[g])})
 const min=mhc?.006:.002, max=mhc?4.502:.723;
 order.forEach((r,i)=>{
    let yy=y+21+step*i;
    tx(12,yy+step/2+7,cb[r.sender]||r.sender,22,500);
    libs.forEach((g,j)=>{
       let x=X+W*j,val=r[g+'_prob_x1000'],s=val?Math.log(+val/min)/Math.log(max/min):0;
       const cc='#'+[0,1,2].map(idx=>Math.round([219,241,235][idx]*(1-s)+[14,71,96][idx]*s).toString(16).padStart(2,'0')).join('');
       box(x+2,yy+1,W-4,step-2,val?cc:'#F0F2F4');
       tx(x+W/2,yy+step/2+7,val||'—',22,500,val?(s>.57?'#ffffff':ink):'#7C8B92','middle')
    });
 });
 let base=y+21+step*order.length;
 tx(X+2,base+32,'CellChat score × 1,000',20,500,soft);
 if(!mhc)tx(1185,base+32,'—   not reported',20,400,soft,'end');
 return base+53
}
async function sc(){
 reset();
 key(29,libs,'symbols');
 title(8,92,'A','Myeloid cells',24);title(555,92,'B','Share of myeloid cells (%)',24);
 chart(11,[74,122,556,394],9,133,522);
 let x0=743,step=10.55;
 for(let j=0;j<=40;j+=10){let x=x0+step*j;line(x,118,x,540);tx(x,570,j,20,400,soft,'middle')}
 const subtypes=['Kupffer_cell','Mac_Ptprm','Mac_Ccl3','cMo','ncMo','cDC1','cDC2','migDC','pDC'];
 subtypes.forEach((t,i)=>{
   let y=137+47*i;tx(x0-17,y+7,t.replace('Kupffer_cell','Kupffer cell'),21,400,ink,'end');
   line(x0,y,x0+step*40,y,tint,1);
   libs.forEach((g,j)=>{
      let r=my.find(v=>v.group===g&&v.annotation===t);
      if(!r)throw Error('unmatched '+t);
      let x=x0+100*step*r.count/r.denominator,b=y+(j-1)*11;
      if(j===0)dot(x,b,6.2,colors[g]);else if(j===1)box(x-6,b-6,12,12,colors[g]);else buffer+='<path d="M'+x+' '+(b-7)+'l7.5 13h-15z" fill="'+colors[g]+'"/>'
   });
 });
 title(8,626,'C','Marker expression');chart(11,[71,663,1286,313],5,640,1191);
 await save('Fig5',945,libs);
 reset();
 title(6,35,'A','Cxcl10–Cxcr3 signaling to T cells');
 let h=matrix('Cxcl10-Cxcr3',100,57);
 line(7,h+5,1191,h+5);

 title(6,h+56,'B','Observed differences and a candidate mechanism');
 const v0=h+103;
 const mid=(x,y,t,size=23,b=400,c=ink)=>tx(x,y,t,size,b,c,'middle');
 for(const [j,t] of ['Serum','Hypothesis','Liver'].entries()){
   const x=j*423+6,col=j===1?'#956323':hot;
   buffer+='<rect x="'+x+'" y="'+v0+'" width="342" height="176" rx="5" fill="'+(j===1?'#FFFAEF':'#F3F8F8')+'" stroke="'+col+'" stroke-width="2.1" '+(j===1?'stroke-dasharray="8 6"':'')+'/>';
   mid(x+171,v0+40,t,23,700,col);
   if(j<2)buffer+='<path d="M'+(x+342)+' '+(v0+88)+'h81" fill="none" stroke="#987439" stroke-dasharray="7 5" stroke-width="2.7"/>';
 }
 let cmp=k=>{let d=SUM.find(r=>r.endpoint===k&&r.group==='D'),f=SUM.find(r=>r.endpoint===k&&r.group==='F');return (100*(1-f.mean/d.mean)).toFixed(1)};
 mid(177,v0+93,'IFN-γ   −'+cmp('IFNg')+'%',25,600);
 mid(177,v0+135,'CXCL10   −'+cmp('CXCL10')+'%',25,600);
 mid(600,v0+85,'Reduced recruitment of',22);
 mid(600,v0+117,'CXCR3-positive T cells',22);
 mid(600,v0+148,'to the liver?',22);
 mid(1023,v0+93,'CD3+ / CD45+',25,600);
 mid(1023,v0+135,'−22.25 percentage points',22,500);
 mid(600,v0+228,'Sintilimab+D-1553+IN10018   vs   D-1553+Sintilimab',21,500,soft);
 await save('Fig6',h+357,libs);
 for(const [num,id] of [[9,4],[10,5],[12,6]]){
    reset();
    key(30,libs);
    const titleA=num===9?'Major cell types':num===10?'Hepatocyte populations':'T and NK cells';
    title(5,93,'A',titleA);title(723,93,'B','Composition by library');
    const a=num===9?[125,57,647,450]:num===10?[61,64,672,459]:[100,58,603,428];
    const b=num===9?[842,35,442,461]:num===10?[842,39,460,479]:[783,35,483,434];
    chart(num,a,5,130,673);
    chart(num,b,716,118,468,num===9?'M1002 35h35v13h-35Z':num===10?'M970 39h40v15h-40Z':'M908 35h35v14h-35Z');
    if(num!==12){
       let cy=num===9?673:676;
       title(6,cy,'C','Marker expression');
       const dim=num===9?[41,620,1243,343]:[42,637,1163,443];
       const height=chart(num,dim,4,cy+17,1192);
       await save('FigS'+id,Math.ceil(cy+height+49),libs);
    }else{
       title(6,635,'C','Marker expression');title(760,635,'D','CD8 Cyto/Tex scores');
       chart(12,[32,700,750,259],0,700,729);
       chart(12,[872,581,407,566],750,663,434,'M910 581h37v13h-37Z M1021 595h24v92h-24Z');
       tx(32,1025,'Cells with paired AUCell scores',22,700,ink);
       libs.forEach((g,j)=>{let y=1070+j*47;dot(42,y-7,8,colors[g]);tx(64,y,names[g],21,400);tx(594,y,[55,150,190][j],21,700,ink,'end')});
       await save('FigS6',1290,libs);
    }
 }
 reset();title(8,33,'A','MHC-I signaling to T cells');
 let start=matrix('MHC-I',89,41);
 title(8,start+41,'B','Hepatocyte-to-T-cell ligand–receptor pairs',24);
 key(start+92,libs,'symbols');
 let dy=chart(13,[145,768,1206,410],85,start+108,1058);
 await save('FigS7',Math.ceil(start+dy+129),libs);
 reset();
 title(8,34,'A','Number of inferred interactions');title(626,34,'B','Total interaction strength');
 for(let j=0;j<2;j++){
    let x=j*615+62,y=88,w=506,h=265;
    const high=j===0?3000:.8;
    const gc=j===0?3:4;
    for(let l=0;l<=gc;l++){let yy=y+h-h*l/gc;line(x,yy,x+w,yy);tx(x-10,yy+6,j===0?1000*l:(l/5).toFixed(1),19,400,soft,'end')}
    ['D','F'].forEach((g,a)=>{
      let val=(j===0?[2667,2431]:[.668,.459])[a],xx=x+115+a*240,yy=y+h*(1-val/high);
      box(xx-63,yy,126,y+h-yy,colors[g]);tx(xx,yy-10,val,22,700,ink,'middle');
    })
    line(x,y+h,x+w,y+h,soft,2);
 }
 key(398,['D','F'],'circle');
 title(8,476,'C','D-1553+Sintilimab');title(620,476,'D','Sintilimab+D-1553+IN10018');
 chart(14,[92,662,608,522],5,502,581);chart(14,[725,662,619,522],612,502,580);
 await save('FigS8',1012,['D','F']);
}

(async()=>{await core();await sc()})().catch(e=>{console.error(e);process.exit(1)})
