#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int npair;
static int S[5000];
static int x[N+1], bx[N+1];
static int *pj_list[N+1];
static int cj[N+1];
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
  for(int j=1;j<=N;j++){
    int cnt=0;
    for(int d=1;d<=j;d++) if(j%d==0){ int lo=j/d; for(int m=lo;m*d<=N;m++) cnt++; }
    cj[j]=cnt; pj_list[j]=malloc(sizeof(int)*cnt);
    int k=0;
    for(int d=1;d<=j;d++) if(j%d==0){ int lo=j/d; for(int m=lo;m*d<=N;m++) pj_list[j][k++]=pid[d][m]; }
  }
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
  int *L=pj_list[j];int c=cj[j];
  long long T=0;for(int k=0;k<c;k++)T+=S[L[k]];
  E += 4LL*c-4LL*x[j]*T; x[j]=-x[j]; int add=2*x[j];
  for(int k=0;k<c;k++)S[L[k]]+=add;
}
static long long dj[N+1];
static void calcdj(){
  for(int j=1;j<=N;j++){int *L=pj_list[j];int c=cj[j];long long T=0;for(int k=0;k<c;k++)T+=S[L[k]];dj[j]=4LL*c-4LL*x[j]*T;}
}
static int twoflip(){
  calcdj();
  long long bd=0;int bj=0,bk=0;
  for(int j=1;j<=N;j++)for(int k=j+1;k<=N;k++){
    int g=gtab[j][k];
    long long d=dj[j]+dj[k]+8LL*x[j]*x[k]*mtab[g][k];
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
    int j=perm[ii];int *L=pj_list[j];int c=cj[j];
    long long T=0;for(int k=0;k<c;k++)T+=S[L[k]];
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
  loadS(); polish();
  bestE=E; memcpy(bx,x,sizeof(x)); save("best.txt");
  fprintf(stderr,"init %lld\n",bestE);
  int steps = argc>3?atoi(argv[3]):2000000;
  int tabu[N+1]; for(int i=0;i<=N;i++)tabu[i]=0;
  int lastimp=0;
  for(int it=1;it<=steps;it++){
    calcdj();
    long long bd=1LL<<60;int bj=0;
    for(int j=1;j<=N;j++){
      if(tabu[j]>it && !(E+dj[j]<bestE)) continue;
      if(dj[j]<bd){bd=dj[j];bj=j;}
    }
    if(bj==0){ /* all tabu */ for(int j=1;j<=N;j++) if(dj[j]<bd){bd=dj[j];bj=j;} }
    flip(bj);
    tabu[bj]=it+3+rndi(12);
    if(E<bestE){
      bestE=E; memcpy(bx,x,sizeof(bx)); lastimp=it;
      polish();
      if(E<bestE){bestE=E;memcpy(bx,x,sizeof(bx));}
      save("best.txt"); fprintf(stderr,"it %d best %lld\n",it,bestE);
    }
    if(it-lastimp>20000){ /* restart from best + perturb */
      memcpy(x,bx,sizeof(x)); loadS();
      int k=3+rndi(10);
      for(int t=0;t<k;t++) flip(rndi(N)+1);
      polish();
      lastimp=it;
      if(E<bestE){bestE=E;memcpy(bx,x,sizeof(bx));save("best.txt");fprintf(stderr,"r %d best %lld\n",it,bestE);}
      for(int i=0;i<=N;i++)tabu[i]=0;
    }
  }
  printf("%lld\n",bestE);
  return 0;
}
