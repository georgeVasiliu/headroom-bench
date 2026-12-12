#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define N 504
static int nbr[N][6];
static unsigned long long rng_state=88172645463325252ULL;
static inline unsigned long long rnd(void){ rng_state^=rng_state<<13; rng_state^=rng_state>>7; rng_state^=rng_state<<17; return rng_state;}
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n);}

static int cnt[N], inpath[N];
static int buf[2048], s, e, m, head, tail;

static void build_graph(void){
  int D[3]={7,8,9};
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=(x*8+y)*9+z, k=0;
    int c[3]={x,y,z};
    for(int a=0;a<3;a++)for(int d=-1;d<=1;d+=2){
      int cc[3]={c[0],c[1],c[2]};
      cc[a]=(cc[a]+d+D[a])%D[a];
      nbr[v][k++]=(cc[0]*8+cc[1])*9+cc[2];
    }
  }
}

static inline void recenter(void){
  if(s<64||e>1984){
    int len=e-s+1; int ns=(2048-len)/2;
    memmove(buf+ns,buf+s,len*sizeof(int)); s=ns; e=ns+len-1;
  }
}
static inline void push_head(int u){
  recenter();
  s--; buf[s]=u; inpath[u]=1; m++; head=u;
  for(int i=0;i<6;i++) cnt[nbr[u][i]]++;
}
static inline void push_tail(int u){
  recenter();
  e++; buf[e]=u; inpath[u]=1; m++; tail=u;
  for(int i=0;i<6;i++) cnt[nbr[u][i]]++;
}
static inline void pop_head(void){
  int v=buf[s]; inpath[v]=0; m--; s++;
  for(int i=0;i<6;i++) cnt[nbr[v][i]]--;
  if(m>0) head=buf[s];
}
static inline void pop_tail(void){
  int v=buf[e]; inpath[v]=0; m--; e--;
  for(int i=0;i<6;i++) cnt[nbr[v][i]]--;
  if(m>0) tail=buf[e];
}

static inline int onward(int u){
  int c=0;
  for(int k=0;k<6;k++){int w=nbr[u][k]; if(!inpath[w]&&cnt[w]==1)c++;}
  return c;
}

/* mode 0: min onward (warnsdorff) 1: max onward 2: random */
static int extend_end(int ishead,int mode){
  int added=0;
  for(;;){
    int endv = ishead?head:tail;
    int cand[6],nc=0;
    for(int i=0;i<6;i++){int u=nbr[endv][i]; if(!inpath[u]&&cnt[u]==1)cand[nc++]=u;}
    if(nc==0)break;
    int pick;
    if(nc==1) pick=cand[0];
    else if(mode==0||mode==1){
      int b = (mode==0)?99:-1, ties[6], c2=0;
      for(int j=0;j<nc;j++){
        int c=onward(cand[j]);
        if(mode==0){ if(c<b){b=c;c2=0;ties[c2++]=cand[j];} else if(c==b) ties[c2++]=cand[j]; }
        else { if(c>b){b=c;c2=0;ties[c2++]=cand[j];} else if(c==b) ties[c2++]=cand[j]; }
      }
      pick=ties[rndint(c2)];
    } else pick=cand[rndint(nc)];
    if(ishead)push_head(pick); else push_tail(pick);
    added++;
  }
  return added;
}

static int best=0;
static int bestseq[600];
static clock_t lastwrite=0;
static double TL=1.0;
static clock_t t0;

static void save_best(const char*fn){
  FILE*f=fopen(fn,"w");
  if(!f)return;
  for(int i=0;i<best;i++){
    int v=bestseq[i];
    int z=v%9; int y=(v/9)%8; int x=v/72;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

static void clear_state(void){
  memset(inpath,0,sizeof inpath); memset(cnt,0,sizeof cnt);
  s=e=1024; m=0; head=tail=-1;
}

static void init_random(int mode){
  clear_state();
  int v0=rndint(N);
  buf[1024]=v0; inpath[v0]=1; m=1; head=tail=v0; s=e=1024;
  for(int i=0;i<6;i++)cnt[nbr[v0][i]]++;
  for(int r=0;r<4;r++){ extend_end(1,mode); extend_end(0,mode); }
}

static void load_best(void){
  clear_state();
  for(int i=0;i<best;i++){
    if(m==0){ buf[1024]=bestseq[0]; inpath[bestseq[0]]=1; m=1; head=tail=bestseq[0]; s=e=1024;
      for(int k=0;k<6;k++)cnt[nbr[bestseq[0]][k]]++; }
    else push_tail(bestseq[i]);
  }
}

int main(int argc,char**argv){
  TL = argc>1? atof(argv[1]) : 5.0;
  unsigned long long seed = argc>2? strtoull(argv[2],0,10):12345ULL;
  const char*outfn = argc>3? argv[3] : "/work/best.txt";
  build_graph();
  rng_state = seed*6364136223846793005ULL+1442695040888963407ULL;
  if(!rng_state) rng_state=1;
  t0=clock(); lastwrite=t0;
  long long iters=0;
  int K=12;
  double T=0.7;

  for(;;){
    int usebest = (best>0) && (rndint(2)==0);
    if(usebest) load_best(); else init_random(rndint(3));
    if(m>best){best=m;memcpy(bestseq,buf+s,m*sizeof(int));save_best(outfn);}
    int runbest=m; int stall=0;
    while(stall<40000){
      if(((iters++)&255)==0){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>TL) goto done;
      }
      int mb=m;
      int ishead=rndint(2);
      int k;
      unsigned long long r=rnd();
      if((r&1023)<180) k=1+rndint(50); else k=1+rndint(K);
      if(k>m-1)k=m-1;
      if(k<1)k=1;
      int saved[64];
      for(int i=0;i<k;i++){ saved[i]= ishead?buf[s]:buf[e]; if(ishead)pop_head(); else pop_tail(); }
      int mode2=rndint(3);
      int g=extend_end(ishead,mode2);
      if(m<mb){
        /* SA acceptance */
        double p = exp((double)(m-mb)/T);
        int acc = ((double)(rnd()>>11)/9007199254740992.0) < p;
        if(!acc){
          for(int i=0;i<g;i++){ if(ishead)pop_head(); else pop_tail(); }
          for(int i=k-1;i>=0;i--){ if(ishead)push_head(saved[i]); else push_tail(saved[i]); }
          stall++;
          continue;
        }
      }
      if(m>runbest){runbest=m;stall=0;} else stall++;
      if(m>best){
        best=m; memcpy(bestseq,buf+s,m*sizeof(int));
        clock_t now=clock();
        if(now-lastwrite > CLOCKS_PER_SEC/5 || best>0){ save_best(outfn); lastwrite=now; }
        fprintf(stderr,"iter %lld best %d\n",iters,best);
      }
    }
  }
done:
  save_best(outfn);
  fprintf(stderr,"DONE best=%d iters=%lld\n",best,iters);
  return 0;
}
