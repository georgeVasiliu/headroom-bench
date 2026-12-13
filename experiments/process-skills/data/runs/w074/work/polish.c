#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int x[N+1];
static int Md[N+1];
static int offs[N+1];
static int *S;
static long long E;
static int divs[N+1][32];
static int ndivs[N+1];
static short *ov;
static int dEarr[N+1];

static int gcdi(int a,int b){ while(b){int t=a%b;a=b;b=t;} return a; }

static void setup(void){
  int tot=0;
  for(int d=1;d<=N;d++){ Md[d]=N/d; offs[d]=tot; tot+=Md[d]; }
  S=malloc(sizeof(int)*tot);
  for(int i=1;i<=N;i++){ ndivs[i]=0; for(int d=1;d<=i;d++) if(i%d==0) divs[i][ndivs[i]++]=d; }
  ov=malloc(sizeof(short)*(N+1)*(N+1));
  memset(ov,0,sizeof(short)*(N+1)*(N+1));
  for(int i=1;i<=N;i++) for(int j=i+1;j<=N;j++){
    int g=gcdi(i,j); int s=0;
    for(int q=0;q<ndivs[g];q++){
      int d=divs[g][q];
      int mi=i/d, mj=j/d; int m=(mi>mj?mi:mj);
      int c=Md[d]-m+1; if(c>0) s+=c;
    }
    ov[i*(N+1)+j]=s; ov[j*(N+1)+i]=s;
  }
}

static void buildS(void){
  for(int d=1;d<=N;d++){ int t=0; for(int m=1;m<=Md[d];m++){ t+=x[m*d]; S[offs[d]+m-1]=t; } }
  E=0; int tot=offs[N]+Md[N];
  for(int k=0;k<tot;k++) E += (long long)S[k]*S[k];
}

static inline int deltaE(int i){
  int delta=-2*x[i]; int dE=0; int nd=ndivs[i];
  for(int q=0;q<nd;q++){
    int d=divs[i][q]; int base=offs[d]+i/d-1; int cnt=Md[d]-i/d+1;
    const int *p=S+base; int acc=0,k=0;
    for(;k+3<cnt;k+=4) acc += p[k]+p[k+1]+p[k+2]+p[k+3];
    for(;k<cnt;k++) acc += p[k];
    dE += 2*delta*acc + 4*cnt;
  }
  return dE;
}
static inline void apply(int i){
  int delta=-2*x[i]; int nd=ndivs[i];
  for(int q=0;q<nd;q++){
    int d=divs[i][q]; int base=offs[d]+i/d-1; int cnt=Md[d]-i/d+1;
    int *p=S+base; for(int k=0;k<cnt;k++) p[k]+=delta;
  }
  x[i]=-x[i];
}

/* best 1- or 2-flip move; returns 0 if none improving */
static int step12(void){
  for(int i=1;i<=N;i++) dEarr[i]=deltaE(i);
  int bestd=0,bi=-1,bj=-1;
  for(int i=1;i<=N;i++) if(dEarr[i]<bestd){bestd=dEarr[i];bi=i;bj=-1;}
  for(int i=1;i<=N;i++){
    int di=dEarr[i]; const short *ovr=ov+i*(N+1);
    for(int j=i+1;j<=N;j++){
      int delta=di+dEarr[j]+8*x[i]*x[j]*(int)ovr[j];
      if(delta<bestd){bestd=delta;bi=i;bj=j;}
    }
  }
  if(bi<0) return 0;
  if(bj<0){ apply(bi); E+=bestd; } else { apply(bi); apply(bj); E+=bestd; }
  return 1;
}

/* best 3-flip move; returns 0 if none improving */
static int step3(void){
  for(int i=1;i<=N;i++) dEarr[i]=deltaE(i);
  int bestd=0,bi=-1,bj=-1,bk=-1;
  for(int i=1;i<=N;i++){
    const short *ovi=ov+i*(N+1);
    int di=dEarr[i], xi8=8*x[i];
    for(int j=i+1;j<=N;j++){
      int base=di+dEarr[j]+xi8*x[j]*(int)ovi[j];
      if(base>=bestd+0) { /* still may improve with k? no: k adds more; if base>=bestd then even with k it could be < bestd, so can't prune */ }
      const short *ovj=ov+j*(N+1);
      int b8=xi8*x[j]*(int)ovi[j];
      for(int k=j+1;k<=N;k++){
        int delta=base + dEarr[k] + 8*x[i]*x[k]*(int)ovi[k] + 8*x[j]*x[k]*(int)ovj[k];
        if(delta<bestd){bestd=delta;bi=i;bj=j;bk=k;}
      }
    }
  }
  if(bi<0) return 0;
  apply(bi); apply(bj); apply(bk); E+=bestd;
  return 1;
}

int main(int argc,char**argv){
  const char*in=argv[1]; const char*out=argv[2];
  int maxtriple = argc>3?atoi(argv[3]):30;
  setup();
  FILE*f=fopen(in,"r"); if(!f){fprintf(stderr,"no input\n");return 1;}
  int i=1; int c;
  while(i<=N && (c=fgetc(f))!=EOF){ if(c=='+')x[i++]=1; else if(c=='-')x[i++]=-1; }
  fclose(f);
  if(i<=N){fprintf(stderr,"short input\n");return 1;}
  buildS();
  fprintf(stderr,"start E=%lld\n",E);
  int t;
  for(t=0;t<maxtriple;t++){
    while(step12());
    int before=E;
    if(!step3()) break;
    fprintf(stderr,"triple -> E=%lld\n",E);
    while(step12());
    if(E>=before) break;
  }
  while(step12());
  FILE*g=fopen(out,"w");
  for(int k=1;k<=N;k++) fputc(x[k]>0?'+':'-',g);
  fputc('\n',g); fclose(g);
  fprintf(stderr,"FINAL E=%lld triples=%d\n",E,t);
  return 0;
}
