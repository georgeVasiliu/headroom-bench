#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int W[N][N], C[N][N];
static int8_t x[N+1], bestx[N+1], startx[N+1];
static int g[N+1];
static long long curE, bestE;
static uint64_t rngstate;
static inline uint32_t rnd(){ rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17; return (uint32_t)(rngstate>>16); }
static double now(){struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+ts.tv_nsec*1e-9;}
static long long energy(const int8_t *a){
 long long e=0;
 for(int d=1;d<=N;d++){int s=0;for(int j=d;j<=N;j+=d){s+=a[j];e+=(long long)s*s;}}
 return e;
}
static void savebest(const char *path){
 char tmp[256]; snprintf(tmp,sizeof tmp,"%s.tmp",path);
 FILE *f=fopen(tmp,"w"); for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f); rename(tmp,path);
}
static void loadstate(const int8_t *a){
 memcpy(x+1,a+1,N); curE=energy(x);
 memset(g,0,sizeof g);
 for(int i=1;i<=N;i++){long long s=0;for(int j=1;j<=N;j++)s+=(long long)W[i-1][j-1]*x[j];g[i]=s;}
}
static inline int delta(int i){return 4*(W[i-1][i-1]-x[i]*g[i]);}
static inline void flip(int i){int old=x[i]; curE+=4LL*(W[i-1][i-1]-old*g[i]); for(int j=1;j<=N;j++)g[j]-=2*old*W[j-1][i-1];x[i]=-old;}
static void pairdescent(){
 for(;;){
   int bi=0,bd=0;
   for(int i=1;i<=N;i++){int de=delta(i);if(de<bd){bd=de;bi=i;}}
   if(bi){flip(bi);continue;}
   int bj=0;bd=0;
   for(int i=1;i<=N;i++){int di=delta(i);for(int j=i+1;j<=N;j++){
     int de=di+delta(j)+8*x[i]*x[j]*W[i-1][j-1];
     if(de<bd){bd=de;bi=i;bj=j;}
   }}
   if(!bj)break;
   flip(bi);flip(bj);
 }
}
static void tripledescent(){
 for(;;){
   pairdescent();
   int D[N+1];
   for(int i=1;i<=N;i++)D[i]=delta(i);
   for(int i=1;i<=N;i++)for(int j=i+1;j<=N;j++)C[i-1][j-1]=8*x[i]*x[j]*W[i-1][j-1];
   int bd=0,bi=0,bj=0,bk=0;
   for(int i=1;i<=N;i++)for(int j=i+1;j<=N;j++){
     int dij=D[i]+D[j]+C[i-1][j-1];
     for(int k=j+1;k<=N;k++){
       int de=dij+D[k]+C[i-1][k-1]+C[j-1][k-1];
       if(de<bd){bd=de;bi=i;bj=j;bk=k;}
     }
   }
   if(!bi)break;
   flip(bi);flip(bj);flip(bk);
 }
}

static int blocksearch(int cyc){
  const int k=20; int ids[20],h[20]; long long F=0,bestF=0; unsigned bestmask=0;
  int D[N+1],ord[N+1];
  for(int i=1;i<=N;i++){D[i]=delta(i);ord[i]=i;}
  // Partially sort a pool by single-flip cost using a simple insertion sort.
  for(int i=2;i<=N;i++){int v=ord[i],j=i-1;while(j>=1&&D[ord[j]]>D[v]){ord[j+1]=ord[j];j--;}ord[j+1]=v;}
  int typ=cyc&3, pool=typ==0?80:(typ==1?250:650);
  if(typ<3){
    for(int a=0;a<k;a++){int r=a+rnd()%(pool-a);int t=ord[a+1];ord[a+1]=ord[r+1];ord[r+1]=t;ids[a]=ord[a+1];}
  }else{
    ids[0]=ord[1+rnd()%100];
    unsigned char used[N+1]={0};used[ids[0]]=1;
    for(int a=1;a<k;a++){int bj=0;long long bs=0x7fffffffffffffffLL;
      for(int j=1;j<=N;j++)if(!used[j]){
        long long score=D[j];
        for(int q=0;q<a;q++){int u=ids[q],v=j;score+=4LL*8*x[u]*x[v]*W[u-1][v-1];}
        score+=rnd()%256;
        if(score<bs){bs=score;bj=j;}
      }
      ids[a]=bj;used[bj]=1;
    }
  }
  for(int a=0;a<k;a++)h[a]=D[ids[a]];
  int lim=1<<k;
  for(int gg=1;gg<lim;gg++){
    int v=__builtin_ctz((unsigned)gg),add=(gg&(gg-1))?0:0; // assigned from Gray code below
    unsigned gray=(unsigned)gg^((unsigned)gg>>1);
    add=(gray>>v)&1;
    if(add)F+=h[v];else F-=h[v];
    int iv=ids[v];
    for(int u=0;u<k;u++)if(u!=v){int iu=ids[u];h[u]+=(add?2:-2)*8*x[iv]*x[iu]*W[iv-1][iu-1];}
    if(F<bestF){bestF=F;bestmask=gray;}
  }
  if(bestF<0){
    for(int a=0;a<k;a++)if((bestmask>>a)&1)flip(ids[a]);
    pairdescent();
    return (int)bestF;
  }
  return 0;
}

static int quadgreedy(){
 int D[N+1];for(int i=1;i<=N;i++){D[i]=delta(i);for(int j=1;j<=N;j++)C[i-1][j-1]=8*x[i]*x[j]*W[i-1][j-1];}
 int bd=0,bi=0,bj=0,bk=0,bl=0;
 for(int i=1;i<=N;i++)for(int j=i+1;j<=N;j++){
   int p=D[i]+D[j]+C[i-1][j-1]; const int KK=80;int ks[KK],ts[KK];
   for(int q=0;q<KK;q++)ts[q]=0x7fffffff;
   for(int k=1;k<=N;k++)if(k!=i&&k!=j){int v=p+D[k]+C[i-1][k-1]+C[j-1][k-1];if(v<ts[KK-1]){int q=KK-1;while(q&&ts[q-1]>v){ts[q]=ts[q-1];ks[q]=ks[q-1];q--;}ts[q]=v;ks[q]=k;}}
   for(int q=0;q<KK;q++){int k=ks[q],tbest=ts[q];
     for(int l=1;l<=N;l++)if(l!=i&&l!=j&&l!=k){int v=tbest+D[l]+C[i-1][l-1]+C[j-1][l-1]+C[k-1][l-1];if(v<bd){bd=v;bi=i;bj=j;bk=k;bl=l;}}
   }
 }
 if(bi){flip(bi);flip(bj);flip(bk);flip(bl);pairdescent();}
 return bd;
}
static int readseq(const char *p, int8_t *a){FILE*f=fopen(p,"r");if(!f)return 0;int c,i=1;while((c=fgetc(f))!=EOF&&i<=N){if(c=='+'||c=='-')a[i++]=(c=='+')?1:-1;}fclose(f);return i==N+1;}

int main(int argc,char**argv){
 double seconds=argc>1?atof(argv[1]):30;
 rngstate=argc>2?strtoull(argv[2],0,10):123456789;
 int mode=argc>3?atoi(argv[3]):0;
 const char*out=argc>4?argv[4]:"/work/solution.txt";
 // W_ij = total coefficient of x_i*x_j in all squared progression sums.
 for(int d=1;d<=N;d++){int L=N/d;for(int a=1;a<=L;a++)for(int b=1;b<=L;b++){W[d*a-1][d*b-1]+=L-(a>b?a:b)+1;}}
 if(readseq(out,startx)) {memcpy(bestx,startx,sizeof bestx);} else {for(int i=1;i<=N;i++)bestx[i]=(rnd()&1)?1:-1;}
 bestE=energy(bestx); printf("start best %lld\n",bestE);fflush(stdout);
 double begin=now(), lastprint=begin;
 if(mode==4 || mode==5){
   long long cycles=0;
   while(now()-begin<seconds){
     loadstate(bestx);
     if(cycles){int k=2+rnd()%(mode==5?16:30);for(int q=0;q<k;q++)flip(1+rnd()%N);}
     if(mode==5)tripledescent();else pairdescent();cycles++;
     if(curE<bestE){bestE=curE;memcpy(bestx,x,sizeof x);savebest(out);printf("best %lld cycles %lld\n",bestE,cycles);fflush(stdout);}
   }
   loadstate(bestx);printf("FINAL %lld check %lld cycles %lld\n",bestE,curE,cycles);savebest(out);return 0;
 }
 if(mode==6){
   long long cycles=0; loadstate(bestx);
   pairdescent();
   if(curE<bestE){bestE=curE;memcpy(bestx,x,sizeof x);savebest(out);}
   while(now()-begin<seconds){
     int improvement=blocksearch(cycles);cycles++;
     if(curE<bestE){bestE=curE;memcpy(bestx,x,sizeof x);savebest(out);printf("best %lld cycles %lld blockdelta %d\n",bestE,cycles,improvement);fflush(stdout);}
     if((cycles&7)==0)loadstate(bestx);
   }
   loadstate(bestx);printf("FINAL %lld check %lld cycles %lld\n",bestE,curE,cycles);savebest(out);return 0;
 }
 if(mode==7){
   loadstate(bestx);long long cycles=0;
   while(now()-begin<seconds){int d=quadgreedy();cycles++;if(curE<bestE){bestE=curE;memcpy(bestx,x,sizeof x);savebest(out);printf("best %lld cycle %lld delta %d\n",bestE,cycles,d);fflush(stdout);}else break;}
   loadstate(bestx);printf("FINAL %lld check %lld cycles %lld\n",bestE,curE,cycles);savebest(out);return 0;
 }
 long long totalit=0; int restart=0;
 while(now()-begin<seconds){
   restart++;
   if(restart==1 && mode!=2) loadstate(bestx);
   else {for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;loadstate(x);}
   if(curE<bestE){bestE=curE;memcpy(bestx,x,sizeof x);savebest(out);printf("best %lld it %lld\n",bestE,totalit);fflush(stdout);}
   if(mode==1){
     // Simulated annealing with repeated geometric cooling cycles.
     int cycle=0;
     while(now()-begin<seconds){
       double t0=1500.0, tend=2.0; int steps=300000;
       for(int st=0;st<steps;st++){
         if((st&4095)==0 && now()-begin>=seconds)break;
         double frac=(double)st/steps, T=t0*pow(tend/t0,frac);
         int i=1+rnd()%N, de=delta(i);
         if(de<=0 || (double)rnd()/4294967296.0 < exp(-de/T)) flip(i);
         if(curE<bestE){bestE=curE;memcpy(bestx,x,sizeof x);savebest(out);printf("best %lld it %lld\n",bestE,totalit);fflush(stdout);}
         totalit++;
       }
       cycle++;
       if(cycle&1)loadstate(bestx);else {for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;loadstate(x);}
     }
   } else {
     // Robust tabu search on the quadratic objective.
     int tabu[N+1]={0}; int iter=0, since=0;
     int maxit= mode==2?2000000:200000;
     while(iter<maxit && now()-begin<seconds){
       int bi=0,bd=0x7fffffff;
       for(int i=1;i<=N;i++){int de=delta(i);if((iter>=tabu[i] || curE+de<bestE) && (de<bd || (de==bd && (rnd()&1)))){bd=de;bi=i;}}
       if(!bi){memset(tabu,0,sizeof tabu);continue;}
       flip(bi); iter++;totalit++;since++;
       int tenure = mode==3 ? 30+rnd()%40 : 7+rnd()%15;
       tabu[bi]=iter+tenure;
       if(curE<bestE){bestE=curE;memcpy(bestx,x,sizeof x);savebest(out);since=0;printf("best %lld it %lld r%d\n",bestE,totalit,restart);fflush(stdout);}
       if(since>30000){
         loadstate(bestx); memset(tabu,0,sizeof tabu);
         int k=10+rnd()%40;for(int q=0;q<k;q++)flip(1+rnd()%N);
         since=0;
       }
       if(now()-lastprint>10){printf("progress E %lld best %lld it %lld r%d\n",curE,bestE,totalit,restart);fflush(stdout);lastprint=now();}
     }
   }
 }
 loadstate(bestx);printf("FINAL %lld check %lld iterations %lld\n",bestE,curE,totalit);savebest(out);return 0;
}
