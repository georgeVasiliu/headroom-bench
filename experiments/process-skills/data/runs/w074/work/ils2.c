#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int x[N+1],bestx[N+1],curx[N+1];
static int Md[N+1],offs[N+1];
static int *S,*Scur;
static long long E,bestE,curE;
static int divs[N+1][32],ndivs[N+1];
static short *ov;
static int dEarr[N+1];

static unsigned long long rngstate;
static inline unsigned long long rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static int gcdi(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}

static void setup(void){
  int tot=0;
  for(int d=1;d<=N;d++){Md[d]=N/d;offs[d]=tot;tot+=Md[d];}
  S=malloc(sizeof(int)*tot); Scur=malloc(sizeof(int)*tot);
  for(int i=1;i<=N;i++){ndivs[i]=0;for(int d=1;d<=i;d++)if(i%d==0)divs[i][ndivs[i]++]=d;}
  ov=malloc(sizeof(short)*(N+1)*(N+1)); memset(ov,0,sizeof(short)*(N+1)*(N+1));
  for(int i=1;i<=N;i++)for(int j=i+1;j<=N;j++){
    int g=gcdi(i,j),s=0;
    for(int q=0;q<ndivs[g];q++){int d=divs[g][q];int mi=i/d,mj=j/d;int m=mi>mj?mi:mj;int c=Md[d]-m+1;if(c>0)s+=c;}
    ov[i*(N+1)+j]=s; ov[j*(N+1)+i]=s;
  }
}
static void buildS(void){
  for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=Md[d];m++){t+=x[m*d];S[offs[d]+m-1]=t;}}
  E=0;int tot=offs[N]+Md[N];for(int k=0;k<tot;k++)E+=(long long)S[k]*S[k];
}
static inline int deltaE(int i){
  int delta=-2*x[i],dE=0;
  for(int q=0;q<ndivs[i];q++){
    int d=divs[i][q];int base=offs[d]+i/d-1;int cnt=Md[d]-i/d+1;
    const int *p=S+base;int acc=0,k=0;
    for(;k+3<cnt;k+=4) acc+=p[k]+p[k+1]+p[k+2]+p[k+3];
    for(;k<cnt;k++) acc+=p[k];
    dE+=2*delta*acc+4*cnt;
  }
  return dE;
}
static inline void apply(int i){
  int delta=-2*x[i];
  for(int q=0;q<ndivs[i];q++){
    int d=divs[i][q];int base=offs[d]+i/d-1;int cnt=Md[d]-i/d+1;
    int *p=S+base;for(int k=0;k<cnt;k++)p[k]+=delta;
  }
  x[i]=-x[i];
}
static void descend1(void){
  int improved=1;
  while(improved){improved=0;
    for(int i=1;i<=N;i++){int dE=deltaE(i); if(dE<0){apply(i);E+=dE;improved=1;}}}
}
/* 2-flip steepest descent; also returns least-damage pair (delta>=0) in *li,*lj,*ld */
static int gl_i,gl_j,gl_d;
static void descend2(int maxmoves,int *li,int *lj,int *ld){
  if(!li){li=&gl_i;lj=&gl_j;ld=&gl_d;}
  *li=*lj=-1; *ld=0;
  for(int mv=0;mv<maxmoves;mv++){
    for(int i=1;i<=N;i++) dEarr[i]=deltaE(i);
    int bestd=0,bi=-1,bj=-1;
    int ldb=2147483647,lbi=-1,lbj=-1;
    for(int i=1;i<=N;i++) if(dEarr[i]<bestd){bestd=dEarr[i];bi=i;bj=-1;}
    for(int i=1;i<=N;i++){
      int di=dEarr[i];const short *ovr=ov+i*(N+1);
      for(int j=i+1;j<=N;j++){
        int delta=di+dEarr[j]+8*x[i]*x[j]*(int)ovr[j];
        if(delta<bestd){bestd=delta;bi=i;bj=j;}
        else if(delta>0 && delta<ldb){ldb=delta;lbi=i;lbj=j;}
      }
    }
    if(bi<0){ *li=lbi;*lj=lbj;*ld=ldb; return; }
    if(bj<0){apply(bi);E+=bestd;} else {apply(bi);apply(bj);E+=bestd;}
  }
  *li=*lj=-1;*ld=0;
}
static void save_best(const char*p){
  FILE*f=fopen(p,"w");for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
}
int main(int argc,char**argv){
  rngstate=argc>1?strtoull(argv[1],0,10):12345ULL;
  double tlim=argc>2?atof(argv[2]):10.0;
  const char*out=argc>3?argv[3]:"/work/ils2_best.txt";
  int maxtriple=argc>4?atoi(argv[4]):0;
  setup();
  clock_t start=clock();
  /* load seed */
  int i=1,c;
  FILE*f=fopen(argv[5],"r");
  if(!f){fprintf(stderr,"no seed\n");return 1;}
  while(i<=N&&(c=fgetc(f))!=EOF){if(c=='+')x[i++]=1;else if(c=='-')x[i++]=-1;}
  fclose(f);
  buildS();
  descend1(); descend2(5000,0,0,0);
  curE=E; bestE=E;
  memcpy(curx,x,sizeof(int)*(N+1)); memcpy(Scur,S,sizeof(int)*(offs[N]+Md[N]));
  for(int k=1;k<=N;k++) bestx[k]=x[k];
  save_best(out);
  fprintf(stderr,"start E=%lld\n",bestE);
  long long it=0,lastimp=0;
  int li,lj,ld;
  while(1){
    it++;
    /* kick */
    unsigned r=rnd();
    if((r&3)==0){
      /* pair of multiples of a random d: coordinated move */
      int d=1+(int)(rnd()%(unsigned)N);
      int mm=N/d;
      int a=1+(int)(rnd()%(unsigned)mm);
      int b=1+(int)(rnd()%(unsigned)mm);
      if(mm>1){ while(b==a) b=1+(int)(rnd()%(unsigned)mm); apply(a*d); apply(b*d); }
      else apply(d);
    } else if((r&3)==1 && li>0){
      apply(li); apply(lj);
    } else {
      int k=1+(int)(rnd()%5);
      for(int t=0;t<k;t++) apply(1+(int)(rnd()%(unsigned)N));
    }
    { int tot=offs[N]+Md[N]; E=0; for(int k2=0;k2<tot;k2++) E+=(long long)S[k2]*S[k2]; }
    descend1(); descend2(400,&li,&lj,&ld);
    if(E<curE){
      curE=E; memcpy(curx,x,sizeof(int)*(N+1)); memcpy(Scur,S,sizeof(int)*(offs[N]+Md[N]));
      if(E<bestE){ bestE=E; for(int k2=1;k2<=N;k2++) bestx[k2]=x[k2]; save_best(out); lastimp=it;
        fprintf(stderr,"best %lld it %lld t %.1f\n",bestE,it,(double)(clock()-start)/CLOCKS_PER_SEC); }
    } else if(E<=curE+ (long long)(rnd()%30)){
      curE=E; memcpy(curx,x,sizeof(int)*(N+1)); memcpy(Scur,S,sizeof(int)*(offs[N]+Md[N]));
    } else {
      memcpy(x,curx,sizeof(int)*(N+1)); memcpy(S,Scur,sizeof(int)*(offs[N]+Md[N])); E=curE;
    }
    if(it-lastimp>20000){
      /* restart from best */
      memcpy(x,bestx,sizeof(int)*(N+1)); buildS(); descend1(); descend2(5000,0,0,0);
      curE=E; memcpy(curx,x,sizeof(int)*(N+1)); memcpy(Scur,S,sizeof(int)*(offs[N]+Md[N]));
      lastimp=it;
    }
    if(((clock()-start)/(double)CLOCKS_PER_SEC)>tlim) break;
  }
  /* final polish from best */
  memcpy(x,bestx,sizeof(int)*(N+1)); buildS(); descend1(); descend2(10000,0,0,0);
  if(E<bestE){bestE=E;for(int k=1;k<=N;k++)bestx[k]=x[k];}
  save_best(out);
  fprintf(stderr,"FINAL best E=%lld iters=%lld\n",bestE,it);
  (void)maxtriple;
  return 0;
}
