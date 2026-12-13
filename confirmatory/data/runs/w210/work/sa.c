#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 20
static unsigned char L[N][N], rp[N][N], cp[N][N], P[N][N];
static unsigned long long st=88172645463325252ULL;
static inline unsigned long long xr(){st^=st<<13;st^=st>>7;st^=st<<17;return st;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
static inline double rd(){return (xr()>>11)*(1.0/9007199254740992.0);}
static int score(){int c=0;for(int r=0;r<N;r++){unsigned char*rr=rp[r];for(int s=r+1;s<N;s++){unsigned char*Ps=P[s];for(int x=0;x<N;x++){int y=Ps[rr[x]];if(y>x&&Ps[rr[y]]==x)c++;}}}return c;}
static void fixrow(int r){for(int c=0;c<N;c++){P[r][c]=L[r][c];rp[r][L[r][c]]=c;}}
static void fixcol(int c){for(int r=0;r<N;r++)cp[c][L[r][c]]=r;}
static int cyc[N],c1a[N],c2a[N],cl;
static void getcyc(int r0,int a,int b){int r=r0;cl=0;do{cyc[cl]=r;c1a[cl]=rp[r][a];c2a[cl]=rp[r][b];cl++;r=cp[c1a[cl-1]][b];}while(r!=r0&&cl<N);}
static void applyswap(int a,int b){
  for(int i=0;i<cl;i++){int r=cyc[i];L[r][c1a[i]]=b;L[r][c2a[i]]=a;}
  for(int i=0;i<cl;i++){fixrow(cyc[i]);fixcol(c1a[i]);}
}
static void save(const char*fn,int s){
  FILE*f=fopen(fn,"w");
  for(int r=0;r<N;r++){for(int c=0;c<N;c++)fprintf(f,c?" %d":"%d",L[r][c]);fprintf(f,"\n");}
  fclose(f);
}
static unsigned char bestL[N][N];static int best;
static void setbest(){memcpy(bestL,L,sizeof L);}
static void loadbest(){memcpy(L,bestL,sizeof L);for(int r=0;r<N;r++)fixrow(r);for(int c=0;c<N;c++)fixcol(c);}
static void initD20(){
  for(int r=0;r<N;r++)for(int c=0;c<N;c++){int i=r/2,e=r%2,j=c/2,f=c%2;int ii=e?((i-j)%10+10)%10:((i+j)%10);int ee=(e+f)%2;L[r][c]=ii*2+ee;}
  for(int r=0;r<N;r++)fixrow(r);for(int c=0;c<N;c++)fixcol(c);
}
static void rndperm(int*pm,int n){for(int i=0;i<n;i++)pm[i]=i;for(int i=n-1;i>0;i--){int j=rnd(i+1);int t=pm[i];pm[i]=pm[j];pm[j]=t;}}
static void perturb(int k){ /* random row/col/symbol perms (score invariant) */
  int pm[N];unsigned char tmp[N][N];
  for(int t=0;t<k;t++){int typ=rnd(3);
    if(typ==0){rndperm(pm,N);for(int r=0;r<N;r++)memcpy(tmp[r],L[pm[r]],N);memcpy(L,tmp,sizeof tmp);}
    else if(typ==1){rndperm(pm,N);for(int r=0;r<N;r++)for(int c=0;c<N;c++)tmp[r][c]=L[r][pm[c]];memcpy(L,tmp,sizeof tmp);}
    else{rndperm(pm,N);for(int r=0;r<N;r++)for(int c=0;c<N;c++)tmp[r][c]=pm[L[r][c]];memcpy(L,tmp,sizeof tmp);}
  }
  for(int r=0;r<N;r++)fixrow(r);for(int c=0;c<N;c++)fixcol(c);
}
int main(int argc,char**argv){
  const char*out=argc>1?argv[1]:"best.txt";
  double tl=argc>2?atof(argv[2]):60.0;
  st^=(unsigned long long)(argc>3?atoll(argv[3]):12345)*2654435761ULL+12345;
  initD20();
  best=score();setbest();save(out,best);
  int s=best;
  double T=6.0;
  long it=0,lastimp=0;
  clock_t t0=clock();
  double lim=tl*CLOCKS_PER_SEC;
  while((double)(clock()-t0)<lim){
    it++;
    int a=rnd(N),b=rnd(N);if(a==b)continue;
    int r0=rnd(N);getcyc(r0,a,b);
    if(cl<2)continue;
    applyswap(a,b);
    int s2=score();
    if(s2>=s||rd()<exp((s2-s)/T)){s=s2;if(s>best){best=s;setbest();save(out,best);lastimp=it;}}
    else{applyswap(a,b);}
    T*=0.99995; if(T<0.35)T=0.35;
    if(it-lastimp>200000){loadbest();s=best;T=2.5;lastimp=it;perturb(2);}
    if(it%2000000==0){fprintf(stderr,"it=%ld best=%d cur=%d T=%.2f\n",it,best,s,T);}
  }
  fprintf(stderr,"FINAL best=%d it=%ld\n",best,it);
  save(out,best);
  return 0;
}
