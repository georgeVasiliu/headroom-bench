#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int npair;
static int S[5000];
static int x[N+1], bx[N+1];
static int pl[6000], pstart[N+2], cj[N+1];
static int pid[700][700];
static int gtab[N+1][N+1];
static int mtab[N+1][N+1];
static long long E, bestE;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned long long)n);}
static void build(){
  npair=0;
  for(int d=1;d<=N;d++)for(int m=1;m*d<=N;m++){pid[d][m]=npair++;}
  int off=0;
  for(int j=1;j<=N;j++){
    pstart[j]=off;int cnt=0;
    for(int d=1;d<=j;d++) if(j%d==0){ int lo=j/d; for(int m=lo;m*d<=N;m++){pl[off++]=pid[d][m];cnt++;} }
    cj[j]=cnt;
  }
  pstart[N+1]=off;
  for(int i=1;i<=N;i++)for(int j=1;j<=N;j++){int a=i,b=j;while(b){int t=a%b;a=b;b=t;}gtab[i][j]=a;}
  for(int g=1;g<=N;g++)for(int M=g;M<=N;M++){int s=0;for(int d=1;d<=g;d++)if(g%d==0)s+=N/d-M/d+1;mtab[g][M]=s;}
}
static void loadS(){
  for(int d=1;d<=N;d++){int t=0;for(int m=1;m*d<=N;m++){t+=x[m*d];S[pid[d][m]]=t;}}
  E=0;for(int p=0;p<npair;p++)E+=(long long)S[p]*S[p];
}
static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static inline void flip(int j){
  int c=cj[j], st=pstart[j];
  long long T=0;for(int k=st;k<st+c;k++)T+=S[pl[k]];
  E += 4LL*c-4LL*x[j]*T; x[j]=-x[j]; int add=2*x[j];
  for(int k=st;k<st+c;k++)S[pl[k]]+=add;
}
static long long dj[N+1];
static void calcdj(){
  for(int j=1;j<=N;j++){int c=cj[j],st=pstart[j];long long T=0;for(int k=st;k<st+c;k++)T+=S[pl[k]];dj[j]=4LL*c-4LL*x[j]*T;}
}
static int twoflip(){
  calcdj();
  long long bd=0;int bj=0,bk=0;
  for(int j=1;j<=N;j++)for(int k=j+1;k<=N;k++){
    long long d=dj[j]+dj[k]+8LL*x[j]*x[k]*mtab[gtab[j][k]][k];
    if(d<bd){bd=d;bj=j;bk=k;}
  }
  if(bd<0){flip(bj);flip(bk);return 1;}
  return 0;
}
static int sweep(){
  static int perm[N+1];
  for(int i=1;i<=N;i++)perm[i]=i;
  for(int i=N;i>1;i--){int k=rndi(i)+1;int t=perm[i];perm[i]=perm[k];perm[k]=t;}
  int flips=0;
  for(int ii=1;ii<=N;ii++){
    int j=perm[ii];int c=cj[j],st=pstart[j];
    long long T=0;for(int k=st;k<st+c;k++)T+=S[pl[k]];
    if(4LL*c-4LL*x[j]*T<0){flip(j);flips++;}
  }
  return flips;
}
static void descend(){ while(sweep()>0); }
static void polish(){ descend(); while(twoflip()); descend(); }
int main(int argc,char**argv){
  build();
  const char*initf=argc>1?argv[1]:"";
  if(strlen(initf)>0){
    FILE*f=fopen(initf,"r");int i=1;int ch;
    while((ch=fgetc(f))!=EOF && i<=N){ if(ch=='+'){x[i++]=1;} else if(ch=='-'){x[i++]=-1;} }
    fclose(f);
  } else { for(int i=1;i<=N;i++)x[i]=(rndi(2)?1:-1); }
  if(argc>2) rs=strtoull(argv[2],0,10)*2654435761ULL+12345;
  for(int i=0;i<200;i++) rnd();
  int steps = argc>3?atoi(argv[3]):2000000;
  int mode = argc>4?atoi(argv[4]):0;
  double temp = argc>5?atof(argv[5]):8.0;
  loadS(); polish();
  bestE=E; memcpy(bx,x,sizeof(x)); save("best.txt");
  fprintf(stderr,"init %lld\n",bestE);
  int tabu[N+1]; for(int i=0;i<=N;i++)tabu[i]=0;
  int lastimp=0;
  int acclim = 30000;
  for(int it=1;it<=steps;it++){
    if(mode==0){
      calcdj();
      long long bd=1LL<<60;int bj=0;
      for(int j=1;j<=N;j++){
        if(tabu[j]>it && !(E+dj[j]<bestE)) continue;
        if(dj[j]<bd){bd=dj[j];bj=j;}
      }
      if(bj==0){ for(int j=1;j<=N;j++) if(dj[j]<bd){bd=dj[j];bj=j;} }
      flip(bj);
      tabu[bj]=it+3+rndi(12);
    } else {
      int j=rndi(N)+1;int c=cj[j],st=pstart[j];
      long long T=0;for(int k=st;k<st+c;k++)T+=S[pl[k]];
      long long d=4LL*c-4LL*x[j]*T;
      if(d<=0 || (double)rnd()/18446744073709551616.0 < exp(-(double)d/temp)) flip(j);
    }
    if(E<bestE){
      bestE=E; memcpy(bx,x,sizeof(bx)); lastimp=it; save("best.txt");
      fprintf(stderr,"it %d best %lld\n",it,bestE);
    }
    if(it-lastimp>acclim){
      memcpy(x,bx,sizeof(x)); loadS();
      int k=3+rndi(10);
      for(int t=0;t<k;t++) flip(rndi(N)+1);
      if(mode==0) polish();
      lastimp=it;
      if(E<bestE){bestE=E;memcpy(bx,x,sizeof(bx));save("best.txt");fprintf(stderr,"r %d best %lld\n",it,bestE);}
      for(int i=0;i<=N;i++)tabu[i]=0;
    }
  }
  memcpy(x,bx,sizeof(x)); loadS(); polish();
  if(E<bestE){bestE=E;save("best.txt");}
  printf("%lld\n",bestE);
  return 0;
}
