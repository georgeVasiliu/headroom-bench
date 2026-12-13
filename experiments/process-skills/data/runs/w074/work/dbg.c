#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int x[N+1],Md[N+1],offs[N+1],*S; static long long E;
static int divs[N+1][32],ndivs[N+1]; static short *ov;
static int gcdi(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
static void setup(void){
  int tot=0;
  for(int d=1;d<=N;d++){Md[d]=N/d;offs[d]=tot;tot+=Md[d];}
  S=malloc(sizeof(int)*tot);
  for(int i=1;i<=N;i++){ndivs[i]=0;for(int d=1;d<=i;d++)if(i%d==0)divs[i][ndivs[i]++]=d;}
  ov=malloc(sizeof(short)*(N+1)*(N+1));memset(ov,0,sizeof(short)*(N+1)*(N+1));
  for(int i=1;i<=N;i++)for(int j=i+1;j<=N;j++){
    int g=gcdi(i,j),s=0;
    for(int q=0;q<ndivs[g];q++){int d=divs[g][q];int m=i/d>j/d?i/d:j/d;int c=Md[d]-m+1;if(c>0)s+=c;}
    ov[i*(N+1)+j]=s;ov[j*(N+1)+i]=s;}
}
static void buildS(void){for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=Md[d];m++){t+=x[m*d];S[offs[d]+m-1]=t;}}
  E=0;int tot=offs[N]+Md[N];for(int k=0;k<tot;k++)E+=(long long)S[k]*S[k];}
static int deltaE(int i){int delta=-2*x[i],dE=0;
  for(int q=0;q<ndivs[i];q++){int d=divs[i][q];int base=offs[d]+i/d-1;int cnt=Md[d]-i/d+1;
    int acc=0;for(int k=0;k<cnt;k++)acc+=S[base+k];dE+=2*delta*acc+4*cnt;}
  return dE;}
static void apply(int i){int delta=-2*x[i];
  for(int q=0;q<ndivs[i];q++){int d=divs[i][q];int base=offs[d]+i/d-1;int cnt=Md[d]-i/d+1;
    for(int k=0;k<cnt;k++)S[base+k]+=delta;}
  x[i]=-x[i];}
int main(void){
  setup();
  FILE*f=fopen("solution.txt","r");int i=1,c;
  while(i<=N&&(c=fgetc(f))!=EOF){if(c=='+')x[i++]=1;else if(c=='-')x[i++]=-1;}
  fclose(f); buildS(); printf("E=%lld\n",E);
  /* verify deltaE vs brute */
  int bad=0;
  for(int t=1;t<=N;t++){
    int d1=deltaE(t); long long E0=E; apply(t); long long E1=E; 
    long long Eb; {long long ee=0; for(int d=1;d<=N;d++){int s=0;for(int m=1;m<=Md[d];m++){s+=x[m*d];ee+=(long long)s*s;}} Eb=ee;}
    if(E1!=Eb){printf("BAD incr at %d: tracked %lld rebuilt %lld\n",t,E1,Eb);bad++;}
    apply(t);
  }
  printf("deltaE check done, bad=%d\n",bad);
  /* find best triple */
  static int dEarr[N+1]; for(int t=1;t<=N;t++)dEarr[t]=deltaE(t);
  int bestd=0,bi=-1,bj=-1,bk=-1;
  for(int a=1;a<=N;a++){const short*ova=ov+a*(N+1);int xa8=8*x[a];
    for(int b=a+1;b<=N;b++){int base=dEarr[a]+dEarr[b]+xa8*x[b]*(int)ova[b];const short*ovb=ov+b*(N+1);
      for(int cc=b+1;cc<=N;cc++){int delta=base+8*x[a]*x[cc]*(int)ova[cc]+8*x[b]*x[cc]*(int)ovb[cc];
        if(delta<bestd){bestd=delta;bi=a;bj=b;bk=cc;}}}}
  printf("best triple %d %d %d delta %d\n",bi,bj,bk,bestd);
  long long E0=E; apply(bi);apply(bj);apply(bk);
  long long Eb; {long long ee=0; for(int d=1;d<=N;d++){int s=0;for(int m=1;m<=Md[d];m++){s+=x[m*d];ee+=(long long)s*s;}} Eb=ee;}
  printf("after triple: tracked %lld rebuilt %lld (E0=%lld)\n",E+bestd,Eb,E0);
  return 0;
}
