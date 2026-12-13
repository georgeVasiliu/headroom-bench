#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV 504
#define MAXP 512

static int nbr[NV][6];
static unsigned char inS[NV];
static unsigned char degS[NV];
static int comp[NV];
static int csize[NV];
static int ncomp;
static int Ssize;
static int order[NV];
static int posOf[NV];
static int ordN;

static unsigned long long rs=0x243F6A8885A308D3ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)((xr()>>11)%(unsigned long long)n); }
static double urand(void){ return (double)((xr()>>11)/9007199254740992.0); }

static int bestLen=0;
static int curComps[MAXP];
static int curN;
static int stack_[NV];

static void buildNbrs(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z; int k=0;
    nbr[v][k++]=(((x+1)%NX)*NY+y)*NZ+z;
    nbr[v][k++]=(((x+NX-1)%NX)*NY+y)*NZ+z;
    nbr[v][k++]=(x*NY+(y+1)%NY)*NZ+z;
    nbr[v][k++]=(x*NY+(y+NY-1)%NY)*NZ+z;
    nbr[v][k++]=(x*NY+y)*NZ+((z+1)%NZ);
    nbr[v][k++]=(x*NY+y)*NZ+((z+NZ-1)%NZ);
  }
}
static int newcomp(void){ int c=0; while(csize[c]!=0) c++; return c; }

/* returns (dS,dC) predicted; applies */
static void addV(int v){
  int cnt=0, a=-1,b=-1;
  for(int i=0;i<6;i++){int u=nbr[v][i]; if(inS[u]){ if(cnt==0)a=u; else b=u; cnt++; }}
  degS[v]=cnt; inS[v]=1; Ssize++;
  posOf[v]=ordN; order[ordN++]=v;
  for(int i=0;i<6;i++){int u=nbr[v][i]; if(inS[u]) degS[u]++;}
  if(cnt==0){ int c=newcomp(); comp[v]=c; csize[c]=1; ncomp++; }
  else if(cnt==1){ int c=comp[a]; comp[v]=c; csize[c]++; }
  else {
    int ca=comp[a], cb=comp[b];
    if(ca!=cb){
      if(csize[ca]<csize[cb]){
        for(int i=0;i<ordN;i++){int u=order[i]; if(inS[u]&&comp[u]==ca) comp[u]=cb;}
        csize[cb]+=csize[ca]; csize[ca]=0;
      } else {
        for(int i=0;i<ordN;i++){int u=order[i]; if(inS[u]&&comp[u]==cb) comp[u]=ca;}
        csize[ca]+=csize[cb]; csize[cb]=0;
      }
      comp[v]=comp[a]; csize[comp[a]]++; ncomp--;
    } else { /* cycle, disallowed upstream */ }
  }
}
static void removeV(int v){
  int cnt=degS[v];
  for(int i=0;i<6;i++){int u=nbr[v][i]; if(inS[u]) degS[u]--;}
  inS[v]=0; Ssize--;
  { int p=posOf[v]; int last=order[--ordN]; order[p]=last; posOf[last]=p; }
  int c=comp[v]; csize[c]--;
  if(cnt==2){
    int start=-1;
    for(int i=0;i<6;i++){int u=nbr[v][i]; if(inS[u]){start=u;break;}}
    int nc=newcomp(); int sp=0,cntv=0; stack_[sp++]=start;
    comp[start]=nc;
    while(sp>0){ int u=stack_[--sp]; cntv++;
      for(int i=0;i<6;i++){int w=nbr[u][i]; if(inS[w]&&comp[w]==c){comp[w]=nc; stack_[sp++]=w;}}
    }
    csize[c]-=cntv; csize[nc]=cntv; ncomp++;
  } else if(cnt==0){ csize[c]=0; ncomp--; }
}
/* check whether adding w is legal; return dC prediction or -99 */
static int addDelta(int w,int*cntout){
  int cnt=0,aa=-1,bb=-1;
  for(int i=0;i<6;i++){int u=nbr[w][i]; if(inS[u]){ if(cnt==0)aa=u; else bb=u; cnt++; }}
  *cntout=cnt;
  if(cnt>2) return -99;
  if(cnt==0) return +1;
  if(cnt==1){ if(degS[aa]>1) return -99; return 0; }
  if(degS[aa]>1||degS[bb]>1) return -99;
  if(comp[aa]==comp[bb]) return -99;
  return -1;
}
static void save(const char*out){
  FILE*f=fopen(out,"w");
  for(int i=0;i<curN;i++){ int v=curComps[i]; int x=v/(NY*NZ),y=(v/NZ)%NY,z=v%NZ; fprintf(f,"%d %d %d\n",x,y,z); }
  fclose(f);
}
static int extractLargest(int*out){
  int bc=-1,bs=-1;
  for(int i=0;i<NV;i++) if(csize[i]>bs){bs=csize[i];bc=i;}
  if(bc<0) return 0;
  int e=-1;
  for(int i=0;i<ordN;i++){int u=order[i]; if(comp[u]==bc && degS[u]<=1){e=u;break;}}
  if(e<0) return 0;
  int n=0,prev=-1,cur=e;
  while(cur>=0){ out[n++]=cur; int nxt=-1;
    for(int i=0;i<6;i++){int w=nbr[cur][i]; if(inS[w]&&comp[w]==bc&&w!=prev){nxt=w;break;}}
    prev=cur; cur=nxt; if(n==bs) break; }
  return n;
}
int main(int argc,char**argv){
  buildNbrs();
  unsigned long long seed=argc>1?strtoull(argv[1],0,10):1ULL;
  double tl=argc>2?atof(argv[2]):10.0;
  const char*out=argc>3?argv[3]:"/work/best2.txt";
  int PEN=argc>4?atoi(argv[4]):3;
  double T0=argc>5?atof(argv[5]):1.8;
  double T1=argc>6?atof(argv[6]):0.10;
  long long STAG=argc>7?atoll(argv[7]):0;
  double CYC=argc>8?atof(argv[8]):0.0;
  rs=seed*6364136223846793005ULL+1442695040888963407ULL; if(!rs)rs=1;
  clock_t t0=clock();
  memset(csize,0,sizeof(csize));
  long long iters=0,lastImp=0; double T=1.0;
  int v0=rnd(NV); addV(v0);
  while(1){
    iters++;
    if((iters&255)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tl) break;
      { double ph = CYC>0 ? fmod(el,CYC)/CYC : el/tl; T = T0*(1.0-ph)+T1; }
      if(STAG>0 && bestLen>0 && iters-lastImp>STAG){
        memset(inS,0,NV); memset(degS,0,NV); memset(csize,0,sizeof(csize)); ordN=0; Ssize=0; ncomp=0;
        for(int i=0;i<curN;i++) addV(curComps[i]);
        lastImp=iters;
      }
    }
    if(ordN==0){ addV(rnd(NV)); continue; }
    int mv=rnd(100);
    if(mv<50){
      int e=-1;
      for(int t=0;t<10;t++){ int u=order[rnd(ordN)]; if(degS[u]<=1){e=u;break;} }
      if(e<0) e=order[rnd(ordN)];
      int w=nbr[e][rnd(6)];
      if(inS[w]) continue;
      int cnt; int dC=addDelta(w,&cnt);
      if(dC==-99) continue;
      int delta = 1 - PEN*dC;
      if(delta>=0 || urand() < exp((double)delta/T)) addV(w);
    } else if(mv<90){
      int v=order[rnd(ordN)];
      int cnt=degS[v];
      int dC = (cnt==2)?+1:((cnt==0)?-1:0);
      int delta = -1 - PEN*dC;
      if(delta>=0 || urand() < exp((double)delta/T)) removeV(v);
    } else {
      int v=order[rnd(ordN)];
      int cnt=degS[v];
      int dC=(cnt==2)?+1:((cnt==0)?-1:0);
      int delta=-1-3*dC;
      if(delta<0 && urand()>=exp((double)delta/T)) continue;
      removeV(v);
      int w=rnd(NV);
      if(inS[w]) continue;
      int c2; int dC2=addDelta(w,&c2);
      if(dC2==-99) continue;
      int delta2=1-PEN*dC2;
      if(delta2>=0 || urand()<exp((double)delta2/T)) addV(w);
    }
    if(ncomp==1 && Ssize>bestLen){
      curN=extractLargest(curComps);
      if(curN>bestLen){ bestLen=curN; lastImp=iters; save(out); fprintf(stderr,"it %lld best %d\n",iters,bestLen); }
    }
  }
  printf("BEST %d iters %lld\n",bestLen,iters);
  return 0;
}
