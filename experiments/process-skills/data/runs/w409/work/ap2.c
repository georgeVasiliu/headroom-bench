#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define NN 650
int N=NN;
int x[NN+2],L[NN+2],nd[NN+2],dv[NN+2][32];
int P[NN+2][NN+2];
long long T[NN+2][NN+2],Cj[NN+2],G[NN+2],E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rnd01(){return (rnd()>>11)*(1.0/9007199254740992.0);}
void build(){for(int j=1;j<=N;j++){nd[j]=0;for(int d=1;d<=j;d++)if(j%d==0)dv[j][nd[j]++]=d;}
 for(int d=1;d<=N;d++)L[d]=N/d;
 for(int j=1;j<=N;j++){long long c=0;for(int t=0;t<nd[j];t++){int d=dv[j][t];c+=L[d]-j/d+1;}Cj[j]=c;}}
void recompute(){E=0;for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=L[d];m++){t+=x[d*m];P[d][m]=t;}
 long long s=0;for(int m=L[d];m>=1;m--){s+=P[d][m];T[d][m]=s;E+=(long long)P[d][m]*P[d][m];}}}
void flip(int j){int dx=-2*x[j];
 for(int t=0;t<nd[j];t++){int d=dv[j][t],k0=j/d;
  for(int m=k0;m<=L[d];m++){int o=P[d][m],n=o+dx;E+=(long long)n*n-(long long)o*o;P[d][m]=n;}
  for(int m=1;m<k0;m++)T[d][m]+=(long long)dx*(L[d]-k0+1);
  for(int m=k0;m<=L[d];m++)T[d][m]+=(long long)dx*(L[d]-m+1);}
 x[j]=-x[j];}
long long deltaJ(int j){long long g=0;for(int t=0;t<nd[j];t++){int d=dv[j][t];g+=T[d][j/d];}
 return 4*Cj[j]-4LL*x[j]*g;}
void all_deltas(long long*dl){for(int j=1;j<=N;j++)G[j]=0;
 for(int d=1;d<=N;d++){int Ld=L[d];for(int k=1;k<=Ld;k++)G[d*k]+=T[d][k];}
 for(int j=1;j<=N;j++)dl[j]=4*Cj[j]-4LL*x[j]*G[j];}
long long dl[NN+2];
int tabuuntil[NN+2];
long long descend(){int c=0;for(;;){all_deltas(dl);int b=-1;long long bd=0;
 for(int j=1;j<=N;j++)if(dl[j]<bd){bd=dl[j];b=j;}
 if(b<0)break;flip(b);c++;}return c;}
/* pair improvement using top-K by delta */
int K=100;int cand[NN+2];long long dvals[NN+2];
long long pair_descend(){int tot=0;
 for(;;){
  all_deltas(dl);
  /* pick top K smallest deltas */
  int m=0;
  for(int j=1;j<=N;j++)cand[j-1]=j;
  /* partial selection sort K times (K small) */
  int cnt=K<N?K:N;
  for(int i=0;i<cnt;i++){int bi=i;for(int t=i+1;t<N;t++)if(dl[cand[t]]<dl[cand[bi]])bi=t;int tmp=cand[i];cand[i]=cand[bi];cand[bi]=tmp;}
  long long bestd=0;int bi=-1,bj=-1;
  for(int i=0;i<cnt;i++){int a=cand[i];flip(a);
   for(int t=i+1;t<cnt;t++){int b=cand[t];long long d2=deltaJ(b);long long dd=dl[a]+d2;
    if(dd<bestd){bestd=dd;bi=a;bj=b;}}
   flip(a);}
  if(bi<0)break;
  flip(bi);flip(bj);tot+=2;
 }
 return tot;}
/* flip all multiples of d */
int multmove(){
 long long bestd=0;int bd=-1;
 for(int d=1;d<=N;d++){int Ld=L[d];long long tot=0;
  for(int k=1;k<=Ld;k++){int j=d*k;tot+=deltaJ(j);flip(j);} 
  for(int k=1;k<=Ld;k++)flip(d*k);
  if(tot<bestd){bestd=tot;bd=d;}}
 if(bd>0){int Ld=L[bd];for(int k=1;k<=Ld;k++)flip(bd*k);return 1;}
 return 0;}
void readseed(const char*fn){FILE*f=fopen(fn,"r");if(!f){fprintf(stderr,"no seed\n");exit(1);}
 int c,k=1;while((c=fgetc(f))!=EOF&&k<=N){if(c=='+')x[k++]=1;else if(c=='-')x[k++]=-1;}fclose(f);
 if(k<=N){fprintf(stderr,"short seed\n");exit(1);}}
void saveseed(const char*fn){FILE*f=fopen(fn,"w");for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int xs[NN+2];
void savex(){for(int i=1;i<=N;i++)xs[i]=x[i];}
void loadx(){for(int i=1;i<=N;i++)x[i]=xs[i];recompute();}
int main(int argc,char**argv){
 build();
 const char*seedf=argc>1?argv[1]:"/work/best.txt";
 const char*outf=argc>2?argv[2]:"/work/best2.txt";
 int rounds=argc>3?atoi(argv[3]):20;
 long long iters=argc>4?atoll(argv[4]):2000000LL;
 int tmin=argc>5?atoi(argv[5]):6;
 int tmax=argc>6?atoi(argv[6]):20;
 readseed(seedf);
 recompute();descend();pair_descend();
 long long gbest=E;savex();saveseed(outf);
 printf("init local opt %lld\n",gbest);fflush(stdout);
 for(int r=0;r<rounds;r++){
  if(r>0){ /* kick from global best */
   loadx();
   int kk=2+(int)(rnd()%12);
   for(int t=0;t<kk;t++)flip(1+(int)(rnd()%N));
  }
  for(int j=1;j<=N;j++)tabuuntil[j]=0;
  long long locbest=E;
  for(long long it=1;it<=iters;it++){
   all_deltas(dl);
   int b=-1;long long bd=0;
   for(int j=1;j<=N;j++){ if(tabuuntil[j]>it && E+dl[j]>=locbest) continue;
    if(dl[j]<bd){bd=dl[j];b=j;} }
   if(b<0){ for(int j=1;j<=N;j++) if(dl[j]<bd){bd=dl[j];b=j;} }
   if(b<0)b=1+(int)(rnd()%N);
   flip(b);
   tabuuntil[b]=it+tmin+(int)(rnd()%(tmax-tmin+1));
   if(E<locbest){locbest=E;savex();
    if(E<gbest){gbest=E;saveseed(outf);printf("r%d it%lld new best %lld\n",r,it,gbest);fflush(stdout);} }
  }
  loadx();descend();pair_descend();
  while(multmove()){descend();}
  if(E<gbest){gbest=E;saveseed(outf);printf("r%d post new best %lld\n",r,gbest);fflush(stdout);}
 }
 printf("BEST %lld\n",gbest);return 0;}
