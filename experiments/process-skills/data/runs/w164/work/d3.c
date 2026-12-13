#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int N=650;
static int *W,*g_,*Wpp;
#define Wp(p,q) W[(p)*(N+1)+(q)]
static signed char *x;
static long long curE;
static void flip(int p){ int xp=x[p]; int delta=-4*(xp*g_[p]-Wpp[p]); x[p]=-xp; int d2=2*x[p]; int*Wr=W+p*(N+1); for(int q=1;q<=N;q++) g_[q]+=d2*Wr[q]; curE+=delta; }
static void initg(void){ for(int p=1;p<=N;p++){int s=0;int*Wr=W+p*(N+1);for(int q=1;q<=N;q++)s+=x[q]*Wr[q];g_[p]=s;} }
static long long computeE(void){ long long E=0; for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];E+=(long long)t*t;}} return E; }
static void descend(void){ int im=1; while(im){im=0;for(int p=1;p<=N;p++){int delta=-4*(x[p]*g_[p]-Wpp[p]); if(delta<0){flip(p);im=1;}}}}
static void descend2(void){ int im=1; while(im){im=0;for(int p=1;p<=N;p++){int xp=x[p],gp=g_[p];for(int q=p+1;q<=N;q++){int d=-4*(xp*gp-Wpp[p]+x[q]*g_[q]-Wpp[q])+8*xp*x[q]*Wp(p,q); if(d<0){flip(p);flip(q);im=1;goto nx;}} nx:;}}}
static int descend3(void){ /* returns number of improving moves */
  int cnt=0;
  for(int p=1;p<=N;p++){
    int xp=x[p], gp=g_[p];
    int ap=-4*(xp*gp-Wpp[p]);
    for(int q=p+1;q<=N;q++){
      int xq=x[q];
      int base=ap-4*(xq*g_[q]-Wpp[q])+8*xp*xq*Wp(p,q);
      int t1=8*xp*Wp(p,q), t2=8*xq*Wp(q,q);
      for(int r=q+1;r<=N;r++){
        int d=base-4*(x[r]*g_[r]-Wpp[r])+8*xp*x[r]*Wp(p,r)+8*xq*x[r]*Wp(q,r);
        if(d<0){ flip(p);flip(q);flip(r); cnt++; goto out; }
      }
      (void)t1;(void)t2;
    }
  }
  out: return cnt;
}
int main(int argc,char**argv){
  const char*initf=argv[1]; const char*fn=argv[2];
  int maxit=argc>3?atoi(argv[3]):20;
  W=calloc((size_t)(N+1)*(N+1),sizeof(int)); g_=calloc(N+1,sizeof(int)); Wpp=calloc(N+1,sizeof(int));
  x=malloc(N+1);
  for(int d=1;d<=N;d++){int L=N/d;for(int i=1;i<=L;i++)for(int j=1;j<=L;j++){int mx=i>j?i:j;Wp(i*d,j*d)+=L-mx+1;}}
  for(int p=1;p<=N;p++)Wpp[p]=Wp(p,p);
  { FILE*f=fopen(initf,"r"); int i=1,c; while((c=fgetc(f))!=EOF&&i<=N){ if(c=='+')x[i++]=1; else if(c=='-')x[i++]=-1;} fclose(f); }
  initg(); curE=computeE();
  fprintf(stderr,"start E=%lld\n",curE);
  for(int it=0;it<maxit;it++){
    descend(); descend2(); descend();
    int c=descend3();
    if(c==0) break;
    fprintf(stderr,"it=%d E=%lld\n",it,curE);
  }
  descend(); descend2(); descend();
  long long E2=computeE();
  fprintf(stderr,"final E=%lld (check %lld)\n",curE,E2);
  FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  return 0;
}
