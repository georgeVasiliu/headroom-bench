#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 20
static int L[N][N],pos[N][N],rs[N],stamp[N],curstamp=0;
static inline int twocyc(int r,int s){curstamp++;int cnt=0;const int*Ls=L[s];const int*pr=pos[r];
 for(int c=0;c<N;c++){if(stamp[c]==curstamp)continue;int x=c,len=0;
  while(stamp[x]!=curstamp){stamp[x]=curstamp;x=pr[Ls[x]];len++;} if(len==2)cnt++;}return cnt;}
static void recompute_row(int r){int t=0;for(int s=0;s<N;s++)if(s!=r)t+=twocyc(r,s);rs[r]=t;}
static int tot(void){int t=0;for(int r=0;r<N;r++)t+=rs[r];return t/2;}
static void load(const char*fn){FILE*f=fopen(fn,"r");for(int r=0;r<N;r++)for(int c=0;c<N;c++)if(fscanf(f,"%d",&L[r][c])!=1)exit(1);fclose(f);
 for(int r=0;r<N;r++)for(int c=0;c<N;c++)pos[r][L[r][c]]=c;for(int r=0;r<N;r++)recompute_row(r);}
static void save(const char*fn){FILE*f=fopen(fn,"w");for(int r=0;r<N;r++){for(int c=0;c<N;c++)fprintf(f,"%d%c",L[r][c],c==N-1?'\n':' ');}fclose(f);}
static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static unsigned long long rng=88172645463325252ULL;
static inline unsigned long long RND(void){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng;}
static int best=0,bestL[N][N];static const char*outf;
static int cyc[N],ck,cr,cs,cors,coss;
static void apply(int r,int s){
  int pi[N];for(int c=0;c<N;c++)pi[c]=pos[r][L[s][c]];
  int c0=RND()%N;ck=0;int x=c0;do{cyc[ck++]=x;x=pi[x];}while(x!=c0);
  for(int i=0;i<ck;i++){int c=cyc[i];int a=L[r][c],b=L[s][c];L[r][c]=b;L[s][c]=a;pos[r][b]=c;pos[s][a]=c;}
  cr=r;cs=s;cors=rs[r];coss=rs[s];recompute_row(r);recompute_row(s);
}
static inline void undo(void){
  for(int i=0;i<ck;i++){int c=cyc[i];int a=L[cr][c],b=L[cs][c];L[cr][c]=b;L[cs][c]=a;pos[cr][b]=c;pos[cs][a]=c;}
  rs[cr]=cors;rs[cs]=coss;
}
int main(int argc,char**argv){
  double budget=atof(argv[3]),T0=atof(argv[4]),ct=atof(argv[5]);
  if(argc>6)rng=strtoull(argv[6],0,10);
  load(argv[1]);outf=argv[2];
  int cur=tot();best=cur;memcpy(bestL,L,sizeof L);
  double t0=now();long long it=0;
  while(now()-t0<0.15*budget){int r=RND()%N,s=RND()%N;if(r==s)continue;if(r>s){int t=r;r=s;s=t;}apply(r,s);}
  cur=tot();if(cur>best){best=cur;memcpy(bestL,L,sizeof L);save(outf);}
  fprintf(stderr,"rand %d\n",cur);
  double ph0=now();
  while(1){
    double el=now()-t0;if(el>budget)break;
    double frac=(now()-ph0)/ct; if(frac>=1){ph0=now();frac=0;}
    double T=T0*pow(0.02/T0,frac);
    int r=RND()%N,s=RND()%N;if(r==s)continue;if(r>s){int t=r;r=s;s=t;}
    apply(r,s);int d=(rs[r]+rs[s])-(cors+coss);it++;
    int acc=d>=0;
    if(!acc){double u=(double)(RND()>>11)*(1.0/9007199254740992.0);if(u<exp((double)d/T))acc=1;}
    if(acc){cur+=d;if(cur>best){best=cur;memcpy(bestL,L,sizeof L);save(outf);fprintf(stderr,"best %d t=%.1f\n",best,el);}}
    else undo();
  }
  memcpy(L,bestL,sizeof L);save(outf);fprintf(stderr,"FINAL %d it=%lld\n",best,it);printf("%d\n",best);return 0;
}
