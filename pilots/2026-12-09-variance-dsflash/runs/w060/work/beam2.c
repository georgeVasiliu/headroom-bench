#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV 504
#define MAXB 3000
#define MAXC (12*MAXB+16)

int NB[NV][6];
unsigned long long rs=88172645463325252ULL;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)rs; }

typedef struct { unsigned char inS[NV]; unsigned char degS[NV]; unsigned short path[NV]; short len; short e0,e1; } St;
static St *cur, *nxt;
int clen[MAXB], ce0[MAXB], ce1[MAXB];
int nclen[MAXB], nce0[MAXB], nce1[MAXB];

typedef struct { int p; unsigned char end; unsigned char u; } Ch;
static Ch *ch;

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

/* score: sum over both ends of #available extensions (smaller better) */
static inline int avail(const unsigned char* inS, const unsigned char* degS, int e){
  int c=0;
  for(int i=0;i<6;i++){ int w=NB[e][i]; if(!inS[w]&&degS[w]==1) c++; }
  return c;
}

int main(int argc,char**argv){
  initg();
  int B = argc>1?atoi(argv[1]):1000;
  double tlim = argc>2?atof(argv[2]):10.0;
  int mode = argc>3?atoi(argv[3]):0;
  if(B>MAXB)B=MAXB;
  cur=malloc(sizeof(St)*MAXB); nxt=malloc(sizeof(St)*MAXB);
  ch=malloc(sizeof(Ch)*MAXC);
  int* cs=malloc(sizeof(int)*MAXC);
  clock_t t0=clock();
  long runs=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlim) break;
    runs++;
    /* init beam with B random starts */
    for(int b=0;b<B;b++){
      St* s=&cur[b];
      memset(s->inS,0,NV); memset(s->degS,0,NV);
      int st=rnd()%NV;
      s->inS[st]=1;
      for(int i=0;i<6;i++) s->degS[NB[st][i]]=1;
      s->path[0]=st; s->len=1; s->e0=st; s->e1=st;
    }
    int L=1; int ncount=B;
    while(1){
      int nc=0;
      for(int b=0;b<ncount;b++){
        St* s=&cur[b];
        int ends[2]={s->e0,s->e1};
        int ne = (s->e0==s->e1)?1:2;
        for(int k=0;k<ne;k++){
          int e=ends[k];
          for(int i=0;i<6;i++){
            int u=NB[e][i];
            if(s->inS[u]) continue;
            if(s->degS[u]!=1) continue;
            /* child */
            int other = (k==0)? s->e1 : s->e0;
            int sc;
            /* new end u: avail = #{w in NB[u]: !inS[w] && degS[w]==0} */
            int a1=0;
            for(int j=0;j<6;j++){ int w=NB[u][j]; if(!s->inS[w]&&s->degS[w]==0) a1++; }
            int a2=0;
            if(other!=e){
              for(int j=0;j<6;j++){ int w=NB[other][j];
                if(s->inS[w]||s->degS[w]!=1) continue;
                /* w is candidate of other; invalid if w adjacent to u */
                int adj=0; for(int t=0;t<6;t++) if(NB[u][t]==w){adj=1;break;}
                if(!adj) a2++;
              }
            } else a2=a1;
            sc = a1 + a2;
            if(mode==1) sc = -(a1+a2);
            if(nc<MAXC){ ch[nc].p=b; ch[nc].end=k; ch[nc].u=u; cs[nc]=sc; nc++; }
          }
        }
      }
      if(nc==0) break;
      /* select best B by score with bucketing (scores in small range) */
      int smin=1000,smax=-1000;
      for(int i=0;i<nc;i++){ if(cs[i]<smin)smin=cs[i]; if(cs[i]>smax)smax=cs[i]; }
      int range = smax-smin+1;
      int *cnt = calloc(range,sizeof(int));
      for(int i=0;i<nc;i++) cnt[cs[i]-smin]++;
      int take=0, thr=smin;
      for(thr=smin;thr<=smax;thr++){ if(take+cnt[thr-smin]>=B){ break; } take+=cnt[thr-smin]; }
      int need = B-take;
      /* materialize children with score < thr : all; score==thr: sample need */
      int out=0;
      /* reservoir for thr bucket */
      int *sel = malloc(sizeof(int)*(need>0?need:1));
      int nsel=0; int seen=0;
      for(int i=0;i<nc;i++){
        if(cs[i]<thr){ 
          /* copy immediately */
          Ch* c=&ch[i]; St* s=&cur[c->p]; St* d=&nxt[out];
          if(getenv("DBG2")&&L<4){ printf("L=%d child p=%d len=%d e0=%d e1=%d end=%d u=%d pathlast=%d\n",L,c->p,s->len,s->e0,s->e1,c->end,c->u,s->path[s->len-1]); }
          memcpy(d->inS,s->inS,NV); memcpy(d->degS,s->degS,NV);
          int e = c->end? s->e1 : s->e0;
          int other = c->end? s->e0 : s->e1;
          /* append u at end e */
          memcpy(d->path,s->path,s->len*sizeof(unsigned short));
          if(e==s->e1){ d->path[s->len]=c->u; d->e0=s->e0; d->e1=c->u; }
          else { memmove(d->path+1,d->path,s->len*sizeof(unsigned short)); d->path[0]=c->u; d->e0=c->u; d->e1=s->e1; }
          d->len=s->len+1;
          d->inS[c->u]=1;
          for(int j=0;j<6;j++) d->degS[NB[c->u][j]]++;
          out++;
        } else if(cs[i]==thr){
          seen++;
          if(nsel<need){ sel[nsel++]=i; }
          else { int r=rnd()%seen; if(r<need) sel[r]=i; }
        }
      }
      for(int t=0;t<nsel;t++){
        Ch* c=&ch[sel[t]]; St* s=&cur[c->p]; St* d=&nxt[out];
        memcpy(d->inS,s->inS,NV); memcpy(d->degS,s->degS,NV);
        int e = c->end? s->e1 : s->e0;
        memcpy(d->path,s->path,s->len*sizeof(unsigned short));
        if(e==s->e1){ d->path[s->len]=c->u; d->e0=s->e0; d->e1=c->u; }
        else { memmove(d->path+1,d->path,s->len*sizeof(unsigned short)); d->path[0]=c->u; d->e0=c->u; d->e1=s->e1; }
        d->len=s->len+1;
        d->inS[c->u]=1;
        for(int j=0;j<6;j++) d->degS[NB[c->u][j]]++;
        out++;
      }
      free(sel); free(cnt);
      /* swap */
      St* tmp=cur; cur=nxt; nxt=tmp;
      ncount=out; if(ncount>B)ncount=B;
      L++;
      if(getenv("DBG")){
        for(int b=0;b<ncount;b++){ St* s=&cur[b];
          if(s->len!=L){ printf("BADLEN b=%d len=%d L=%d\n",b,s->len,L); exit(1);} 
          unsigned char seen[NV]; memset(seen,0,NV); int cnt=0;
          for(int i=0;i<L;i++){ int v=s->path[i]; if(v>=NV||seen[v]){ printf("BADPATH b=%d at %d v=%d L=%d\n",b,i,v,L); exit(1);} seen[v]=1; cnt++; }
          if(cnt!=L){printf("BADCNT\n");exit(1);}
          for(int i=0;i+1<L;i++){ int a=s->path[i],bb=s->path[i+1]; int ok=0; for(int t=0;t<6;t++) if(NB[a][t]==bb) ok=1; if(!ok){printf("NOTADJ b=%d i=%d L=%d a=%d bb=%d e0=%d e1=%d\n",b,i,L,a,bb,s->e0,s->e1);exit(1);} }
        }
      }
      if(L>bestlen){
        bestlen=L; memcpy(bestpath,cur[0].path,L*sizeof(unsigned short));
        if(bestlen>=300) break;
      }
    }
  }
  printf("runs=%ld bestlen=%d\n",runs,bestlen);
  savebest("/work/best.txt");
  return 0;
}
