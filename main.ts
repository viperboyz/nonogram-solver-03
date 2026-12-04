import{mkdirSync,readdirSync,readFileSync,writeFileSync}from'node:fs';
import{join}from'node:path';
const Z=129,NF=-1/0,E=Math.exp,Q=Math.log1p,F=Float64Array,J=Int8Array;
const F2=new F(81*Z),B2=new F(81*Z),FS=new F(128),ES=new F(128),WF=new F(128),WE=new F(128),PW=new F(129),MG=new F(128),OT=new J(128);
let W=0,WL=1e9;
function ld(a,b){if(a===NF)return b;if(b===NF)return a;const m=a>b?a:b;return m+Q(E(-Math.abs(a-b)));}
function sp(x){return x>30?x:Q(E(x));}
function DP(B,L,lg,id){const k=B.length,at=(i,j)=>i*Z+j;
PW[0]=0;for(let p=0;p<L;p++)PW[p+1]=PW[p]+WF[p];
const bw=(a,b)=>PW[b]-PW[a];
F2[at(0,0)]=0;
for(let j=1;j<=L;j++)F2[at(0,j)]=F2[at(0,j-1)]+WE[j-1];
for(let i=1;i<=k;i++){F2[at(i,0)]=id;const b=B[i-1];
for(let j=1;j<=L;j++){let v=F2[at(i,j-1)]+WE[j-1];
if(j>=b){const pr=j-b===0?F2[at(i-1,0)]:F2[at(i-1,j-b-1)]+WE[j-b-1],q=pr+bw(j-b,j);v=lg?ld(v,q):q<v?q:v;}
F2[at(i,j)]=v;}}
B2[at(0,L)]=0;
for(let j=L-1;j>=0;j--)B2[at(0,j)]=B2[at(0,j+1)]+WE[j];
for(let i=1;i<=k;i++){B2[at(i,L)]=id;const b=B[k-i];
for(let j=L-1;j>=0;j--){let v=B2[at(i,j+1)]+WE[j];
if(j+b<=L){const su=j+b===L?B2[at(i-1,L)]:B2[at(i-1,j+b+1)]+WE[j+b],q=bw(j,j+b)+su;v=lg?ld(v,q):q<v?q:v;}
B2[at(i,j)]=v;}}
for(let p=0;p<L;p++){let f=id;
for(let i=0;i<k;i++){const b=B[i],s0=p-b+1>0?p-b+1:0,s1=p<L-b?p:L-b;
for(let s=s0;s<=s1;s++){const pr=s===0?F2[at(i,0)]:F2[at(i,s-1)]+WE[s-1];
const su=s+b===L?B2[at(k-i-1,L)]:B2[at(k-i-1,s+b+1)]+WE[s+b];
const q=pr+bw(s,s+b)+su;f=lg?ld(f,q):q<f?q:f;}}
let e=id;
for(let i=0;i<=k;i++){const q=F2[at(i,p)]+B2[at(k-i,p+1)];e=lg?ld(e,q):q<e?q:e;}
FS[p]=f;ES[p]=e+WE[p];}
return F2[at(k,L)];}
function Y(B,vl,L,md){W+=md?6:1;
for(let p=0;p<L;p++){if(md){const l=vl[p]>30?30:vl[p]<-30?-30:vl[p];WF[p]=-sp(-l);WE[p]=-sp(l);}
else{const v=vl[p];WE[p]=v*v;const d=1-v;WF[p]=d*d;}}
const t=DP(B,L,md,md?NF:1/0);
if(md){if(t===NF)return NF;for(let p=0;p<L;p++)MG[p]=(FS[p]-WF[p])-(ES[p]-WE[p]);return t;}
if(t>=1e18/2)return null;
for(let p=0;p<L;p++)OT[p]=FS[p]<=ES[p]?2:1;
return OT;}
function LN(g,w,h,A,ax){let b=0;const n=ax?w:h,m=ax?h:w;
for(let i=0;i<n;i++){let k=0,c=0,ok=1;
for(let j=0;j<=m;j++){const f=j<m&&g[ax?j*w+i:i*w+j]===2;
if(f)c++;else if(c){if(k>=A[i].length||A[i][k++]!==c){ok=0;break;}c=0;}}
if(!ok||k!==A[i].length)b++;}
return b;}
function BP(p,mi){const{w,h,R,C}=p,n=w*h;
const rm=new F(n),cm=new F(n),bl=new F(n);
const lr=new F(Math.max(w,h)),lc=new F(Math.max(w,h));
let it=0,md=1/0;
for(let t=0;t<mi;t++){it=t+1;md=0;
for(let y=0;y<h;y++){for(let x=0;x<w;x++)lr[x]=cm[y*w+x];
if(Y(R[y],lr,w,1)===NF)return{bl,it,md,st:'c'};
for(let x=0;x<w;x++){const c=y*w+x;
const nv=.5*rm[c]+.5*MG[x],d=Math.abs(nv-rm[c]);if(d>md)md=d;rm[c]=nv;}
if(W>WL)return{bl,it,md,st:'b'};}
for(let x=0;x<w;x++){for(let y=0;y<h;y++)lc[y]=rm[y*w+x];
if(Y(C[x],lc,h,1)===NF)return{bl,it,md,st:'c'};
for(let y=0;y<h;y++){const c=y*w+x;
const nv=.5*cm[c]+.5*MG[y],d=Math.abs(nv-cm[c]);if(d>md)md=d;cm[c]=nv;}
if(W>WL)return{bl,it,md,st:'b'};}
for(let c=0;c<n;c++)bl[c]=rm[c]+cm[c];
if(md<.01)break;}
return{bl,it,md,st:'o'};}
function RR(p,sv,mi,be){const{w,h,R,C}=p,n=w*h;
const x=Float64Array.from(sv),b=new F(n),r=new F(n);
const ln=new F(Math.max(w,h)),rf=new F(Math.max(w,h)),bn=new J(n);
let bb=1e9;
for(let it=0;it<mi;it++){
if(it%10===0){const bd=LN(bn,w,h,R,0)+LN(bn,w,h,C,1);if(bd<bb)bb=bd;if(it>=100&&bb>.25*(w+h))return{gr:bn,ok:0};}
for(let xx=0;xx<w;xx++){for(let y=0;y<h;y++)ln[y]=x[y*w+xx];
const pl=Y(C[xx],ln,h,0);if(!pl)return{gr:bn,ok:0};
for(let y=0;y<h;y++)b[y*w+xx]=pl[y]===2?1:0;}
for(let i=0;i<n;i++)bn[i]=b[i]===1?2:1;
if(!LN(bn,w,h,R,0))return{gr:bn,ok:1};
for(let y=0;y<h;y++){for(let xx=0;xx<w;xx++)rf[xx]=2*b[y*w+xx]-x[y*w+xx];
const pl=Y(R[y],rf,w,0);if(!pl)return{gr:bn,ok:0};
for(let xx=0;xx<w;xx++)r[y*w+xx]=pl[xx]===2?1:0;}
for(let i=0;i<n;i++)bn[i]=r[i]===1?2:1;
if(!LN(bn,w,h,C,1))return{gr:bn,ok:1};
for(let i=0;i<n;i++)x[i]+=be*(r[i]-b[i]);
if(W>WL)return{gr:bn,ok:0};}
return{gr:bn,ok:0};}
function S(p,lim){const{w,h,R,C}=p;WL=lim;
const sg=x=>1/(1+Math.exp(-Math.max(-30,Math.min(30,x))));
for(const bi of[30,60,100]){if(W>WL)break;
const bp=BP(p,bi);if(bp.st!=='o')continue;
const st=new F(w*h);
for(let c=0;c<st.length;c++)st[c]=sg(bp.bl[c]);
for(const be of[.3,.2]){const r=RR(p,st,500,be);if(r.ok)return r.gr;if(W>WL)break;}}
const fl=new F(w*h).fill(.5);
const r=RR(p,fl,500,.3);if(r.ok)return r.gr;
return new J(w*h);}
const I=process.env.MAKEFUN_INPUT_DIR??'/input',O=process.env.MAKEFUN_OUTPUT_DIR??'/output';
for(const id of readdirSync(I).sort()){
const t=readFileSync(join(I,id,'puzzle.txt'),'utf8').split('\n').filter(l=>l.length);
const[w,h]=t[0].split(' ').map(Number),cl=l=>l==='0'?[]:l.split(' ').map(Number),R=[],C=[];
for(let y=0;y<h;y++)R.push(cl(t[1+y]));
for(let x=0;x<w;x++)C.push(cl(t[1+h+x]));
const cap=Math.min(W+400000,1600000),g=S({w,h,R,C},cap);
let o='';for(let y=0;y<h;y++){for(let x=0;x<w;x++)o+=g[y*w+x]===2?'#':'.';o+='\n';}
console.error(id+': '+w+'x'+h+' totalW='+W);
mkdirSync(join(O,id),{recursive:true});
writeFileSync(join(O,id,'solution.txt'),o);}
console.error('done totalW='+W);
