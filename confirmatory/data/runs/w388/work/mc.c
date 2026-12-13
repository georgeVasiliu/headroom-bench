#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int x[N+1];
static int off[N+1], nd[N+1];
static int *S, *T;
static int ndiv[N+1], divs[N+1][32], tval[N+1][32];
static long long E;
static int bestx[N+1];
static long long bestE;
static int K=2;
static int viol[N+1];
static int vlist[N+1], nvl=0, vpos[N+1];

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(rnd()%(unsigned)m); }

static void init_arrays(void){
  int tot=0;
  for(int d=1;d<=N;d++){ nd[d]=N/d; off[d]=tot; tot+=nd[d]+1; }
  S=malloc(sizeof(int)*(size_t)tot); T=malloc(sizeof(int)*(size_t)tot);
  for(int i=1;i<=N;i++){ ndiv[i]=0; for(int d=1;d<=i;d++) if(i%d==0){ divs[i][ndiv[i]]=d; tval[i][ndiv[i]]=i/d; ndiv[i]++; } }
}
static long long full_recompute(void){
  long long e=0;
  for(int d=1;d<=N;d++){
    int s=0,acc=0,v=0;
    for(int m=1;m<=nd[d];m++){ s+=x[m*d]; S[off[d]+m]=s; if(s>=K||s<=-K) v++; }
    for(int m=nd[d];m>=1;m--){ acc+=S[off[d]+m]; T[off[d]+m]=acc; }
    for(int m=1;m<=nd[d];m++) e += (long long)S[off[d]+m]*S[off[d]+m];
    viol[d]=v;
  }
  E=e; return e;
}
static void rebuild_vlist(void){
  nvl=0;
  for(int d=1;d<=N;d++) if(viol[d]>0){ vpos[d]=nvl; vlist[nvl++]=d; }
}
static inline long long flip_delta(int i){
  int dx=-2*x[i]; long long delta=0;
  for(int q=0;q<ndiv[i];q++){ int d=divs[i][q], t=tval[i][q];
    delta += 2LL*dx*T[off[d]+t] + (long long)dx*dx*(nd[d]-t+1);
  }
  return delta;
}
static inline void do_flip(int i){
  int dx=-2*x[i];
  for(int q=0;q<ndiv[i];q++){ int d=divs[i][q], t=tval[i][q]; int o=off[d], nm=nd[d];
    int acc=0;
    for(int m=nm;m>=t;m--){ acc+=dx; T[o+m]+=acc; S[o+m]+=dx; }
    int c=dx*(nm-t+1);
    for(int m=1;m<t;m++) T[o+m]+=c;
  }
  x[i]=-x[i];
}
static void save(const char*fn){
  FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
/* recompute viol for divisors of i */
static inline void fix_viol(int i){
  for(int q=0;q<ndiv[i];q++){ int d=divs[i][q], o=off[d], nm=nd[d], v=0;
    for(int m=1;m<=nm;m++){ int s=S[o+m]; if(s>=K||s<=-K) v++; }
    int old=viol[d]; viol[d]=v;
    if(old==0&&v>0){ vpos[d]=nvl; vlist[nvl++]=d; }
    else if(old>0&&v==0){ int p=vpos[d]; int last=vlist[--nvl]; vlist[p]=last; vpos[last]=p; }
  }
}

int main(int argc,char**argv){
  double secs = argc>1?atof(argv[1]):10.0;
  if(argc>2) rs=strtoull(argv[2],0,10);
  if(!rs) rs=12345;
  const char*fn = argc>3?argv[3]:"best.txt";
  const char*in = argc>4?argv[4]:"";
  K = argc>5?atoi(argv[5]):2;
  double noise = argc>6?atof(argv[6]):0.05;
  long long patience = argc>7?atoll(argv[7]):400000;
  init_arrays();
  if(in[0]){
    FILE *f=fopen(in,"r"); if(f){int c,i=1; while((c=fgetc(f))!=EOF&&i<=N){ if(c=='+')x[i++]=1; else if(c=='-')x[i++]=-1;} fclose(f);} 
    for(int i=1;i<=N;i++) if(!x[i]) x[i]=(rnd()&1)?1:-1;
  } else for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
  bestE=full_recompute(); rebuild_vlist(); memcpy(bestx,x,sizeof(x)); save(fn);
  clock_t t0=clock();
  long long iters=0, lastimp=0; int rounds=0;
  int tmp[N+1];
  while((double)(clock()-t0)/CLOCKS_PER_SEC < secs){
    rounds++;
    while(1){
      iters++;
      int bi=-1; long long bd=0;
      if(nvl>0 && rnd()%100 >= (int)(noise*100)){
        int d=vlist[rndi(nvl)], o=off[d], nm=nd[d], cnt=0;
        for(int m=1;m<=nm;m++){ int s=S[o+m]; if(s>=K||s<=-K) tmp[cnt++]=m; }
        if(cnt==0){ continue; }
        int m0=tmp[rndi(cnt)];
        /* candidates i=k*d, k=1..m0 */
        for(int k=1;k<=m0;k++){ int i=k*d; long long dd=flip_delta(i); if(bi<0||dd<bd){bd=dd;bi=i;} }
      } else {
        bi=1+rndi(N); bd=flip_delta(bi);
      }
      do_flip(bi); E+=bd; fix_viol(bi);
      if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save(fn); lastimp=iters;
        fprintf(stderr,"round %d NEW best=%lld viol=%d t=%.2f it=%lld\n",rounds,bestE,nvl,(double)(clock()-t0)/CLOCKS_PER_SEC,iters);
      }
      if(iters-lastimp>patience) break;
      if((iters&255)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>=secs) break;
    }
    /* greedy E2 descent */
    int improved=1,p=0;
    while(improved && p<30){ improved=0; p++;
      for(int i=1;i<=N;i++){ long long dd=flip_delta(i); if(dd<0){ do_flip(i); E+=dd; improved=1; iters++; } }
      if((double)(clock()-t0)/CLOCKS_PER_SEC>=secs) break;
    }
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save(fn); }
    fprintf(stderr,"round %d best=%lld E=%lld viol=%d t=%.2f it=%lld\n",rounds,bestE,E,nvl,(double)(clock()-t0)/CLOCKS_PER_SEC,iters);
    memcpy(x,bestx,sizeof(x)); full_recompute(); rebuild_vlist();
    int k=5+rndi(30);
    for(int j=0;j<k;j++){ int i=1+rndi(N); do_flip(i); }
    full_recompute(); rebuild_vlist();
    lastimp=iters;
    if((double)(clock()-t0)/CLOCKS_PER_SEC>=secs) break;
  }
  memcpy(x,bestx,sizeof(x)); save(fn);
  printf("best E=%lld score=%lld iters=%lld\n",bestE,1000000000LL/bestE,iters);
  return 0;
}
