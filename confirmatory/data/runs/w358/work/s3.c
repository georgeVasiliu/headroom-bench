#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
#define INF 1000

static int nb[N][6];
static unsigned char cnt[N], inp[N];
static int pb[4*N];
static int plo, phi;

/* saved state */
static unsigned char cnts[N], inps[N];
static int pbs[4*N]; static int plos, phis;

static int best[N]; static int blen=0;
static char *outfile;

static unsigned long long rngstate=88172645463325252ULL;
static double PSCALE=1.0, ACCWORSE=0.01;
static int RUINMAX=34, HEUR=0, SINCE=3000, CONNDESC=0;
static inline unsigned rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return (unsigned)(rngstate>>11); }
static inline double rnd01(void){ return (rnd()&0xFFFFFF)/16777216.0; }

static inline int idx(int x,int y,int z){ return (x*8+y)*9+z; }

static inline void addv(int v){ inp[v]=1; for(int i=0;i<6;i++) cnt[nb[v][i]]++; }
static inline void remv(int v){ inp[v]=0; for(int i=0;i<6;i++) cnt[nb[v][i]]--; }
static inline void pappend(int v){ addv(v); pb[phi++]=v; }
static inline void pprepend(int v){ addv(v); pb[--plo]=v; }

static inline int freecnt(int u){ int f=0; for(int i=0;i<6;i++){int w=nb[u][i]; if(!inp[w]&&cnt[w]==0) f++;} return f; }

static void grow(double p_rand, int tie){
  for(;;){
    int bestf=HEUR? -1:INF, cand[12], endc[12], nc=0;
    int e1=pb[phi-1];
    for(int i=0;i<6;i++){int u=nb[e1][i]; if(!inp[u]&&cnt[u]==1){int f=freecnt(u); if((HEUR==0&&f<bestf)||(HEUR==1&&f>bestf)){bestf=f;nc=0;cand[nc]=u;endc[nc]=1;nc++;} else if(f==bestf){cand[nc]=u;endc[nc]=1;nc++;} }}
    if(phi-plo>1){
      int e0=pb[plo];
      for(int i=0;i<6;i++){int u=nb[e0][i]; if(!inp[u]&&cnt[u]==1){int f=freecnt(u); if((HEUR==0&&f<bestf)||(HEUR==1&&f>bestf)){bestf=f;nc=0;cand[nc]=u;endc[nc]=0;nc++;} else if(f==bestf){cand[nc]=u;endc[nc]=0;nc++;} }}
    }
    if(nc==0) return;
    int pick;
    if(rnd01()<p_rand) pick=(int)(rnd()%(unsigned)nc);
    else { int t = (tie>1 && nc>tie)? tie : nc; pick=(int)(rnd()%(unsigned)t); }
    if(endc[pick]) pappend(cand[pick]); else pprepend(cand[pick]);
  }
}

/* connector DFS */
static int target_w, need;
static int chainbuf[N]; static int clen;
static int bestchain[N]; static int bestclen;
static long nodes, budget;

static int rec(int c){
  if(++nodes>budget) return 1;
  if(cnt[target_w]==need+1){
    int adj=0;
    for(int i=0;i<6;i++) if(nb[c][i]==target_w){adj=1;break;}
    if(adj && clen>bestclen){ bestclen=clen; memcpy(bestchain,chainbuf,clen*sizeof(int)); }
  }
  int cand[6], f[6], m=0;
  for(int i=0;i<6;i++){int v=nb[c][i]; if(!inp[v]&&cnt[v]==1){ f[m]=freecnt(v); cand[m]=v; m++; }}
  for(int i=1;i<m;i++){int kc=cand[i],kf=f[i],j=i-1; while(j>=0&&(CONNDESC? f[j]<kf : f[j]>kf)){f[j+1]=f[j];cand[j+1]=cand[j];j--;} f[j+1]=kf;cand[j+1]=kc;}
  for(int i=0;i<m;i++){
    int v=cand[i];
    addv(v); chainbuf[clen++]=v;
    int ab=rec(v);
    clen--; remv(v);
    if(ab) return 1;
  }
  return 0;
}

/* try to connect A=pb[plo..plo+i) and B=pb[plo+j..phi) with a chain from u=pb[plo+i-1] to w=pb[plo+j].
   chunk already removed from state. Returns 1 on success (path updated). */
static int connect(int i,int j,long bud){
  int u=pb[plo+i-1], w=pb[plo+j];
  target_w=w;
  need = (phi-(plo+j) > 1)?1:0;
  remv(w);
  clen=0; bestclen=-1; nodes=0; budget=bud;
  rec(u);
  addv(w); /* restore w */
  if(bestclen<0) return 0;
  /* rebuild path: A + chain + [w] + B[1:] */
  int bstart=plo+j+1, blen2=phi-bstart;
  int newpos=plo+i+bestclen+1;
  if(bstart!=newpos) memmove(pb+newpos, pb+bstart, blen2*sizeof(int));
  int pos=plo+i;
  for(int t=0;t<bestclen;t++){ pb[pos++]=bestchain[t]; addv(bestchain[t]); }
  pb[pos++]=w;
  phi=newpos+blen2;
  return 1;
}

static int validate(int *p,int L){
  /* check induced path */
  static int pos[N]; 
  for(int i=0;i<N;i++) pos[i]=-1;
  for(int i=0;i<L;i++){ if(pos[p[i]]>=0) return 0; pos[p[i]]=i; }
  for(int i=0;i<L;i++){
    int d=0;
    for(int k=0;k<6;k++){ int q=pos[nb[p[i]][k]]; if(q>=0){ d++; if(q!=i-1 && q!=i+1) return 0; } }
    if(i>0 && i<L-1 && d!=2) return 0;
    if((i==0||i==L-1) && L>1 && d!=1) return 0;
  }
  return 1;
}

static void save(void){
  if(!validate(best,blen)){ printf("INTERNAL INVALID %d\n",blen); return; }
  FILE *f=fopen(outfile,"w");
  for(int i=0;i<blen;i++){ int v=best[i]; fprintf(f,"%d %d %d\n", v/72, (v/9)%8, v%9); }
  fclose(f);
}

static void recenter(void){
  int L=phi-plo;
  if(plo<N/2 || phi>3*N){
    memmove(pb+N,pb+plo,L*sizeof(int)); plo=N; phi=N+L;
  }
}
static void restore(void){
  memcpy(cnt,cnts,sizeof(cnt)); memcpy(inp,inps,sizeof(inp));
  memcpy(pb,pbs,sizeof(pb)); plo=plos; phi=phis;
}
static void savestate(void){
  memcpy(cnts,cnt,sizeof(cnt)); memcpy(inps,inp,sizeof(inp));
  memcpy(pbs,pb,sizeof(pb)); plos=plo; phis=phi;
}

int main(int argc,char**argv){
  double dur = (argc>1)? atof(argv[1]) : 10.0;
  unsigned long long seed = (argc>2)? strtoull(argv[2],0,10) : 12345;
  outfile = (argc>3)? argv[3] : (char*)"solution.txt";
  if(argc>4) PSCALE=atof(argv[4]);
  if(argc>5) ACCWORSE=atof(argv[5]);
  if(argc>6) RUINMAX=atoi(argv[6]);
  if(argc>7) HEUR=atoi(argv[7]);
  if(argc>8) SINCE=atoi(argv[8]);
  if(argc>9) CONNDESC=atoi(argv[9]);
  rngstate = seed*2654435761ULL + 88172645463325252ULL;
  if(!rngstate) rngstate=12345;
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=idx(x,y,z),m=0;
    nb[v][m++]=idx((x+1)%7,y,z); nb[v][m++]=idx((x+6)%7,y,z);
    nb[v][m++]=idx(x,(y+1)%8,z); nb[v][m++]=idx(x,(y+7)%8,z);
    nb[v][m++]=idx(x,y,(z+1)%9); nb[v][m++]=idx(x,y,(z+8)%9);
  }
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  double t0=ts.tv_sec+1e-9*ts.tv_nsec;
  /* init: greedy restarts */
  memset(cnt,0,sizeof(cnt)); memset(inp,0,sizeof(inp));
  for(int it=0; it<300; it++){
    memset(cnt,0,sizeof(cnt)); memset(inp,0,sizeof(inp));
    plo=phi=N;
    pappend((int)(rnd()%N));
    grow(0.2,2);
    int L=phi-plo;
    if(L>blen){ blen=L; memcpy(best,pb+plo,L*sizeof(int)); }
  }
  save();
  printf("init %d\n",blen); fflush(stdout);
  /* cur = best */
  memset(cnt,0,sizeof(cnt)); memset(inp,0,sizeof(inp));
  plo=phi=N;
  for(int i=0;i<blen;i++) pappend(best[i]);
  long it=0, acc=0, connok=0, sincelast=0;
  double t;
  for(;;){
    clock_gettime(CLOCK_MONOTONIC,&ts); t=ts.tv_sec+1e-9*ts.tv_nsec;
    if(t-t0>dur) break;
    it++;
    int L=phi-plo;
    if(L<3){
      memset(cnt,0,sizeof(cnt)); memset(inp,0,sizeof(inp));
      plo=phi=N; pappend((int)(rnd()%N)); grow(0.2,2);
      continue;
    }
    savestate();
    double r=rnd01();
    if(r<0.45){
      /* tail/head removal */
      int choices[9]={2,3,5,8,13,21,34,55,1000};
      int mx=choices[rnd()%9]; if(mx>L-1) mx=L-1; if(mx<1) mx=1;
      int k=1+(int)(rnd()%(unsigned)mx);
      if(rnd01()<0.5){ for(int q=0;q<k;q++){ remv(pb[plo+q]); } plo+=k; }
      else { for(int q=0;q<k;q++){ remv(pb[phi-1-q]); } phi-=k; }
      double pr[5]={0.0,0.05,0.1,0.2,0.4};
      grow(pr[rnd()%5]*PSCALE, 1+(int)(rnd()%3));
    } else {
      int i=(int)(rnd()%(unsigned)(L-1));
      int choices[7]={2,3,5,8,13,21,34};
      int mx=1+(int)(rnd()%(unsigned)RUINMAX);
      int j=i+1+(int)(rnd()%(unsigned)mx); if(j>L) j=L;
      for(int q=i;q<j;q++) remv(pb[plo+q]);
      int A=i, Bl=L-j;
      if(A==0 || Bl==0){
        if(A==0&&Bl==0){ restore(); continue; }
        if(A==0){ /* keep B: shift */ memmove(pb+plo,pb+plo+j,Bl*sizeof(int)); phi=plo+Bl; }
        else { phi=plo+A; }
        double pr[4]={0.0,0.05,0.1,0.2};
        grow(pr[rnd()%4]*PSCALE,1+(int)(rnd()%3));
      } else {
        long buds[3]={60,250,800};
        long bud=buds[rnd()%3];
        if(!connect(i,j,bud)){ restore(); continue; }
        connok++;
        double pr[4]={0.0,0.05,0.1,0.2};
        grow(pr[rnd()%4]*PSCALE,1+(int)(rnd()%3));
      }
    }
    int L2=phi-plo;
    if(L2>=L){
      recenter();
      acc++;
      if(L2>blen){
        blen=L2; memcpy(best,pb+plo,L2*sizeof(int));
        save();
        clock_gettime(CLOCK_MONOTONIC,&ts);
        printf("it %ld len %d t %.1f acc %ld conn %ld\n",it,blen,(ts.tv_sec+1e-9*ts.tv_nsec)-t0,acc,connok);
        fflush(stdout);
        sincelast=0;
      }
    } else if(rnd01()<ACCWORSE){
      /* keep worse occasionally */
    } else {
      restore();
    }
    sincelast++;
    if(sincelast>SINCE){
      sincelast=0;
      memset(cnt,0,sizeof(cnt)); memset(inp,0,sizeof(inp));
      plo=phi=N;
      for(int q=0;q<blen;q++) pappend(best[q]);
    }
  }
  save();
  printf("final %d iters %ld acc %ld conn %ld\n",blen,it,acc,connok);
  return 0;
}
