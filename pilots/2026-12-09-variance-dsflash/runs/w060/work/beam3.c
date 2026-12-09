#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV 504
#define MAXB 4000
#define MAXC (12*MAXB+16)

int NB[NV][6];
unsigned long long rs=88172645463325252ULL;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)rs; }

typedef struct { unsigned char inS[NV]; unsigned char degS[NV]; unsigned short path[NV]; short len; short e0,e1; } St;
static St *cur, *nxt;

typedef struct { int p; unsigned char end; unsigned short u; } Ch;
static Ch *ch;
static int *cs;

int bestlen=0; unsigned short bestpath[NV];

static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }

void initg(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z), c=0;
    NB[v][c++]=vid((x+1)%NX,y,z);
    NB[v][c++]=vid((x+NX-1)%NX,y,z);
    NB[v][c++]=vid(x,(y+1)%NY,z);
    NB[v][c++]=vid(x,(y+NY-1)%NY,z);
    NB[v][c++]=vid(x,y,(z+1)%NZ);
    NB[v][c++]=vid(x,y,(z+NZ-1)%NZ);
  }
}

void savebest(const char* fn){
  FILE* f=fopen(fn,"w");
  for(int i=0;i<bestlen;i++){
    int v=bestpath[i];
    int z=v%NZ, y=(v/NZ)%NY, x=v/(NZ*NY);
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

static inline int avail(const unsigned char* inS, const unsigned char* degS, int e){
  int c=0;
  for(int i=0;i<6;i++){ int w=NB[e][i]; if(!inS[w]&&degS[w]==1) c++; }
  return c;
}

/* append vertex u to end `endk` of src producing dst */
static inline void expand(const St* src, int endk, int u, St* dst){
  memcpy(dst->inS, src->inS, NV);
  memcpy(dst->degS, src->degS, NV);
  int len = src->len;
  if(endk==1 || src->e0==src->e1){
    memcpy(dst->path, src->path, len*sizeof(unsigned short));
    dst->path[len]=u;
    dst->e0=src->e0; dst->e1=u;
  } else {
    memmove(dst->path+1, src->path, len*sizeof(unsigned short));
    dst->path[0]=u;
    dst->e0=u; dst->e1=src->e1;
  }
  dst->len=len+1;
  dst->inS[u]=1;
  for(int j=0;j<6;j++) dst->degS[NB[u][j]]++;
}

int validate(const St* s, int L, const char* where){
  if(s->len!=L){ printf("BADLEN %s len=%d L=%d\n",where,s->len,L); return 0; }
  static unsigned char seen[NV];
  memset(seen,0,NV);
  for(int i=0;i<L;i++){ int v=s->path[i]; if(v>=NV||seen[v]){ printf("BADPATH %s i=%d v=%d\n",where,i,v); return 0;} seen[v]=1; }
  for(int i=0;i<L;i++){ if(!s->inS[s->path[i]]){ printf("BADINS %s i=%d\n",where,i); return 0;} }
  for(int i=0;i+1<L;i++){ int a=s->path[i],b=s->path[i+1]; int ok=0; for(int t=0;t<6;t++) if(NB[a][t]==b) ok=1; if(!ok){printf("NOTADJ %s i=%d a=%d b=%d L=%d\n",where,i,a,b,L); return 0;} }
  if(s->e0!=s->path[0]||s->e1!=s->path[L-1]){ printf("BADENDS %s e0=%d p0=%d e1=%d pl=%d\n",where,s->e0,s->path[0],s->e1,s->path[L-1]); return 0;}
  /* induced check via degS */
  for(int i=0;i<L;i++){ int v=s->path[i]; int d=0; for(int t=0;t<6;t++) if(s->inS[NB[v][t]]) d++; if(d>2){ printf("CHORD %s i=%d d=%d\n",where,i,d); return 0;} }
  return 1;
}

int main(int argc,char**argv){
  initg();
  int B = argc>1?atoi(argv[1]):1000;
  double tlim = argc>2?atof(argv[2]):10.0;
  int mode = argc>3?atoi(argv[3]):0;
  if(B>MAXB)B=MAXB;
  cur=malloc(sizeof(St)*MAXB); nxt=malloc(sizeof(St)*MAXB);
  ch=malloc(sizeof(Ch)*MAXC);
  cs=malloc(sizeof(int)*MAXC);
  clock_t t0=clock();
  long runs=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlim) break;
    runs++;
    for(int b=0;b<B;b++){
      St* s=&cur[b];
      memset(s->inS,0,NV); memset(s->degS,0,NV);
      int st=rnd()%NV;
      s->inS[st]=1;
      for(int i=0;i<6;i++) s->degS[NB[st][i]]=1;
      s->path[0]=st; s->len=1; s->e0=st; s->e1=st;
    }
    int L=1, ncount=B;
    while(1){
      int nc=0;
      for(int b=0;b<ncount;b++){
        St* s=&cur[b];
        int ends[2]={s->e0,s->e1};
        int ne = (s->e0==s->e1)?1:2;
        for(int k=0;k<ne;k++){
          int e=ends[k];
          int other = (k==0)? s->e1 : s->e0;
          for(int i=0;i<6;i++){
            int u=NB[e][i];
            if(s->inS[u]||s->degS[u]!=1) continue;
            int a1=0;
            for(int j=0;j<6;j++){ int w=NB[u][j]; if(!s->inS[w]&&s->degS[w]==0) a1++; }
            int a2=0;
            if(other!=e){
              for(int j=0;j<6;j++){ int w=NB[other][j];
                if(s->inS[w]||s->degS[w]!=1) continue;
                int adj=0; for(int t=0;t<6;t++) if(NB[u][t]==w){adj=1;break;}
                if(!adj) a2++;
              }
            } else a2=a1;
            int sc=a1+a2;
            if(mode==1) sc=-(a1+a2);
            if(nc<MAXC){ ch[nc].p=b; ch[nc].end=(unsigned char)k; ch[nc].u=(unsigned short)u; cs[nc]=sc; nc++; }
          }
        }
      }
      if(nc==0) break;
      int smin=1000,smax=-1000;
      for(int i=0;i<nc;i++){ if(cs[i]<smin)smin=cs[i]; if(cs[i]>smax)smax=cs[i]; }
      int range=smax-smin+1;
      int cnt[64]; memset(cnt,0,sizeof(cnt));
      if(range>64){ printf("range too big\n"); return 1; }
      for(int i=0;i<nc;i++) cnt[cs[i]-smin]++;
      int take=0,thr=smin;
      for(thr=smin;thr<=smax;thr++){ if(take+cnt[thr-smin]>=B) break; take+=cnt[thr-smin]; }
      int need=B-take;
      if(need<0)need=0;
      int out=0;
      int *sel=malloc(sizeof(int)*(need>0?need:1));
      int nsel=0,seen=0;
      for(int i=0;i<nc;i++){
        if(cs[i]<thr){ expand(&cur[ch[i].p], ch[i].end, ch[i].u, &nxt[out]); out++; }
        else if(cs[i]==thr){ seen++; if(nsel<need) sel[nsel++]=i; else { int r=rnd()%seen; if(r<need) sel[r]=i; } }
      }
      for(int t=0;t<nsel;t++){ expand(&cur[ch[sel[t]].p], ch[sel[t]].end, ch[sel[t]].u, &nxt[out]); out++; }
      free(sel);
      St* tmp=cur; cur=nxt; nxt=tmp;
      ncount=out; L++;
      if(getenv("DBG")){ for(int b=0;b<ncount;b++) if(!validate(&cur[b],L,"lvl")) { printf("b=%d\n",b); return 1; } }
      if(L>bestlen){ bestlen=L; memcpy(bestpath,cur[0].path,L*sizeof(unsigned short)); }
      if(L>=302) break;
    }
  }
  printf("runs=%ld bestlen=%d\n",runs,bestlen);
  savebest("/work/best.txt");
  return 0;
}
