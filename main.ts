import f from'node:fs';
const Z=71,NF=-1/0,E=Math.exp,Q=Math.log1p,F=Float64Array,J=Int8Array;
const F2=new F(81*Z),B2=new F(81*Z),FS=new F(71),ES=new F(71),WF=new F(71),WE=new F(71),PW=new F(71),MG=new F(71),OT=new J(71),LB=new F(71);
let W=0,WL=1e9,MD=0;
const ld=(a,b)=>a===NF?b:b===NF?a:(a>b?a:b)+Q(E(-Math.abs(a-b)));
function DP(B,L,lg,id){const k=B.length;
for(let p=PW[0]=0;p<L;p++)PW[p+1]=PW[p]+WF[p];
F2[0]=0;
for(let j=1;j<=L;j++)F2[j]=F2[j-1]+WE[j-1];
B2[L]=0;
for(let j=L-1;j>=0;j--)B2[j]=B2[j+1]+WE[j];
for(let i=1;i<=k;i++){F2[i*Z]=id;B2[i*Z+L]=id;const a=B[i-1],b=B[k-i];
for(let j=1;j<=L;j++){let v=F2[i*Z+j-1]+WE[j-1];
if(j>=a){const pr=j-a===0?F2[(i-1)*Z]:F2[(i-1)*Z+j-a-1]+WE[j-a-1],q=pr+(PW[j]-PW[j-a]);v=lg?ld(v,q):q<v?q:v;}
F2[i*Z+j]=v;}
for(let j=L-1;j>=0;j--){let v=B2[i*Z+j+1]+WE[j];
if(j+b<=L){const su=j+b===L?B2[(i-1)*Z+L]:B2[(i-1)*Z+j+b+1]+WE[j+b],q=(PW[j+b]-PW[j])+su;v=lg?ld(v,q):q<v?q:v;}
B2[i*Z+j]=v;}}
for(let p=0;p<L;p++){let f=id,e=id;
for(let i=0;i<=k;i++){if(i<k){const b=B[i],s0=p-b+1>0?p-b+1:0,s1=p<L-b?p:L-b;
for(let s=s0;s<=s1;s++){const pr=s===0?F2[i*Z]:F2[i*Z+s-1]+WE[s-1];
const su=s+b===L?B2[(k-i-1)*Z+L]:B2[(k-i-1)*Z+s+b+1]+WE[s+b];
const q=pr+(PW[s+b]-PW[s])+su;f=lg?ld(f,q):q<f?q:f;}}
const q=F2[i*Z+p]+B2[(k-i)*Z+p+1];e=lg?ld(e,q):q<e?q:e;}
FS[p]=f;ES[p]=e+WE[p];}
return F2[k*Z+L];}
function Y(B,vl,L,md){W+=md?6:1;
for(let p=0;p<L;p++)if(md){const l=vl[p]>30?30:vl[p]<-30?-30:vl[p];WF[p]=-Q(E(-l));WE[p]=-Q(E(l));}
else{const v=vl[p];WE[p]=v*v;WF[p]=(1-v)*(1-v);}
const t=DP(B,L,md,md?NF:1/0);
if(md){if(t===NF)return NF;for(let p=0;p<L;p++)MG[p]=(FS[p]-WF[p])-(ES[p]-WE[p]);return t;}
if(t>=5e17)return null;
for(let p=0;p<L;p++)OT[p]=FS[p]<=ES[p]?2:1;
return OT;}
function PS(S,D,CL,n,m,ax,w){for(let i=0;i<n;i++){for(let j=0;j<m;j++)LB[j]=S[ax?j*w+i:i*w+j];if(Y(CL[i],LB,m,1)===NF)return'c';for(let j=0;j<m;j++){const c=ax?j*w+i:i*w+j,nv=.5*D[c]+.5*MG[j],d=Math.abs(nv-D[c]);if(d>MD)MD=d;D[c]=nv;}if(W>WL)return'b';}return'o';}
function LN(g,p,ax){const{w,h,R,C}=p,A=ax?C:R,n=ax?w:h,m=w+h-n;let b=0;
for(let i=0;i<n;i++){let k=0,c=0,ok=1;
for(let j=0;j<=m;j++){const f=j<m&&g[ax?j*w+i:i*w+j]===2;
if(f)c++;else if(c){if(k>=A[i].length||A[i][k++]!==c){ok=0;break;}c=0;}}
if(!ok||k!==A[i].length)b++;}
return b;}
function BP(p,mi){const{w,h,R,C}=p,n=w*h;
const rm=new F(n),cm=new F(n),bl=new F(n);
for(let t=0;t<mi;t++){MD=0;
let s=PS(cm,rm,R,h,w,0,w);if(s!=='o')return{bl,st:s};
s=PS(rm,cm,C,w,h,1,w);if(s!=='o')return{bl,st:s};
for(let c=0;c<n;c++)bl[c]=rm[c]+cm[c];
if(MD<.01)break;}
return{bl,st:'o'};}
function RR(p,sv,mi,be){const{w,h,R,C}=p,n=w*h;
const x=F.from(sv),b=new F(n),r=new F(n);
const M=Math.max(w,h),ln=new F(M),rf=new F(M);let bn=new J(n);
let bb=1e9;
for(let it=0;it<mi;it++){
if(it%10===0){const bd=LN(bn,p,0)+LN(bn,p,1);if(bd<bb)bb=bd;if(it>=100&&bb>(w+h)/4)return{gr:bn,ok:0};}
for(let xx=0;xx<w;xx++){for(let y=0;y<h;y++)ln[y]=x[y*w+xx];
const pl=Y(C[xx],ln,h,0);if(!pl)return{gr:bn,ok:0};
for(let y=0;y<h;y++)b[y*w+xx]=pl[y]===2?1:0;}
bn=b.map(v=>v?2:1);
if(!LN(bn,p,0))return{gr:bn,ok:1};
for(let y=0;y<h;y++){for(let xx=0;xx<w;xx++)rf[xx]=2*b[y*w+xx]-x[y*w+xx];
const pl=Y(R[y],rf,w,0);if(!pl)return{gr:bn,ok:0};
for(let xx=0;xx<w;xx++)r[y*w+xx]=pl[xx]===2?1:0;}
bn=r.map(v=>v?2:1);
if(!LN(bn,p,1))return{gr:bn,ok:1};
for(let i=0;i<n;i++)x[i]+=be*(r[i]-b[i]);
if(W>WL)return{gr:bn,ok:0};}
return{gr:bn,ok:0};}
function S(p,lim){const{w,h}=p;WL=lim;
const sg=x=>1/(1+E(-(x>30?30:x<-30?-30:x)));
for(const bi of[30,60,100]){if(W>WL)break;
const bp=BP(p,bi);if(bp.st!=='o')continue;
const st=F.from(bp.bl,sg);
for(const be of[.3,.2]){const r=RR(p,st,500,be);if(r.ok)return r.gr;if(W>WL)break;}}
const fl=new F(w*h).fill(.5);
const r=RR(p,fl,500,.3);if(r.ok)return r.gr;
return new J(w*h);}
const I=process.env.MAKEFUN_INPUT_DIR??'/input',O=process.env.MAKEFUN_OUTPUT_DIR??'/output';
for(const id of f.readdirSync(I).sort()){
const t=f.readFileSync(I+'/'+id+'/puzzle.txt','utf8').split('\n').filter(l=>l.length);
const[w,h]=t[0].split(' ').map(Number),cl=l=>l==='0'?[]:l.split(' ').map(Number),R=t.slice(1,1+h).map(cl),C=t.slice(1+h).map(cl);
const g=S({w,h,R,C},Math.min(W+400000,1600000));
let o=g.reduce((s,v,i)=>s+(v===2?'#':'.')+(i%w===w-1?'\n':''),'');
console.error(id+': '+w+'x'+h+' totalW='+W);
f.mkdirSync(O+'/'+id,{recursive:true});
f.writeFileSync(O+'/'+id+'/solution.txt',o);}
console.error('done totalW='+W);
