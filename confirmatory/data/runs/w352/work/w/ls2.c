#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXN 40
int N,L[MAXN][MAXN],colpos[MAXN][MAXN],rowpos[MAXN][MAXN],kk[MAXN][MAXN];
long long total;
unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
static inline double rndd(){return (double)(rnd()>>11)/9007199254740992.0;}
int count_k(int r,int s){int cnt=0,tau[MAXN];for(int c=0;c<N;c++)tau[c]=colpos[s][L[r][c]];for(int c=0;c<N;c++){int d=tau[c];if(d>c&&tau[d]==c)cnt++;}return cnt;}
void build(void){for(int r=0;r<N;r++)for(int c=0;c<N;c++)colpos[r][L[r][c]]=c;for(int c=0;c<N;c++)for(int r=0;r<N;r++)rowpos[c][L[r][c]]=r;total=0;for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){kk[r][s]=count_k(r,s);total+=kk[r][s];}}
long long fullscore(void){long long t=0;for(int r=0;r<N;r++)for(int s=r+1;s<N;s++)t+=count_k(r,s);return t;}
void initrand(void){int pr[MAXN],pc[MAXN],ps[MAXN];for(int i=0;i<N;i++){pr[i]=pc[i]=ps[i]=i;}for(int i=N-1;i>0;i--){int j=rndi(i+1),t=pr[i];pr[i]=pr[j];pr[j]=t;}for(int i=N-1;i>0;i--){int j=rndi(i+1),t=pc[i];pc[i]=pc[j];pc[j]=t;}for(int i=N-1;i>0;i--){int j=rndi(i+1),t=ps[i];ps[i]=ps[j];ps[j]=t;}for(int r=0;r<N;r++)for(int c=0;c<N;c++)L[r][c]=ps[(pr[r]+pc[c])%N];}
void initdih(void){int m=N/2,pr[MAXN],pc[MAXN],ps[MAXN];for(int i=0;i<N;i++){pr[i]=pc[i]=ps[i]=i;}for(int i=N-1;i>0;i--){int j=rndi(i+1),t=pr[i];pr[i]=pr[j];pr[j]=t;}for(int i=N-1;i>0;i--){int j=rndi(i+1),t=pc[i];pc[i]=pc[j];pc[j]=t;}for(int i=N-1;i>0;i--){int j=rndi(i+1),t=ps[i];ps[i]=ps[j];ps[j]=t;}for(int a=0;a<N;a++)for(int b=0;b<N;b++){int sa=a/m,ia=a%m,sb=b/m,ib=b%m,so,io;if(sa==0){io=(ia+ib)%m;so=sb;}else{io=((ia-ib)%m+m)%m;so=1-sb;}L[pr[a]][pc[b]]=ps[so*m+io];}}
/* choose cycles of tau; apply swap; return list of swapped cols in sw[], nsw */
void applyRowSwap(int r1,int r2,int*sw,int*nsw){for(int i=0;i<*nsw;i++){int c=sw[i];int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}for(int c=0;c<N;c++){colpos[r1][L[r1][c]]=c;colpos[r2][L[r2][c]]=c;}
 for(int s=0;s<N;s++){if(s==r1||s==r2)continue;int a=r1<s?r1:s,b=r1<s?s:r1;kk[a][b]=count_k(a,b);a=r2<s?r2:s;b=r2<s?s:r2;kk[a][b]=count_k(a,b);}
 int a=r1<r2?r1:r2,b=r1<r2?r2:r1;kk[a][b]=count_k(a,b);}
void rowpick(int r1,int r2,int*sw,int*nsw){int tau[MAXN],vis[MAXN],cyc[MAXN][MAXN],clen[MAXN],nc=0;
 for(int c=0;c<N;c++){tau[c]=colpos[r2][L[r1][c]];vis[c]=0;}
 for(int c=0;c<N;c++)if(!vis[c]){int len=0,u=c;while(!vis[u]){vis[u]=1;cyc[nc][len++]=u;u=tau[u];}clen[nc++]=len;}
 *nsw=0;int any=0;
 for(int i=0;i<nc;i++){if(clen[i]<2)continue;if(rndd()<0.5){for(int j=0;j<clen[i];j++)sw[(*nsw)++]=cyc[i][j];any=1;}}
 if(!any){int pick=-1,cnt=0;for(int i=0;i<nc;i++)if(clen[i]>=2){cnt++;if(rndi(cnt)==0)pick=i;}if(pick<0)return;for(int j=0;j<clen[pick];j++)sw[(*nsw)++]=cyc[pick][j];}}
void applyColSwap(int c1,int c2,int*sw,int*nsw){for(int i=0;i<*nsw;i++){int r=sw[i];int t=L[r][c1];L[r][c1]=L[r][c2];L[r][c2]=t;}for(int r=0;r<N;r++){rowpos[c1][L[r][c1]]=r;rowpos[c2][L[r][c2]]=r;}}
void colpick(int c1,int c2,int*sw,int*nsw){int tau[MAXN],vis[MAXN],cyc[MAXN][MAXN],clen[MAXN],nc=0;
 for(int r=0;r<N;r++){tau[r]=rowpos[c2][L[r][c1]];vis[r]=0;}
 for(int r=0;r<N;r++)if(!vis[r]){int len=0,u=r;while(!vis[u]){vis[u]=1;cyc[nc][len++]=u;u=tau[u];}clen[nc++]=len;}
 *nsw=0;int any=0;
 for(int i=0;i<nc;i++){if(clen[i]<2)continue;if(rndd()<0.5){for(int j=0;j<clen[i];j++)sw[(*nsw)++]=cyc[i][j];any=1;}}
 if(!any){int pick=-1,cnt=0;for(int i=0;i<nc;i++)if(clen[i]>=2){cnt++;if(rndi(cnt)==0)pick=i;}if(pick<0)return;for(int j=0;j<clen[pick];j++)sw[(*nsw)++]=cyc[pick][j];}}
void printL(void){for(int r=0;r<N;r++){for(int c=0;c<N;c++)printf(c?" %d":"%d",L[r][c]);printf("\n");}}
int bestL[MAXN][MAXN]; long long best;
void noteBest(void){if(total>best){best=total;memcpy(bestL,L,sizeof(L));}}
int main(int argc,char**argv){
 N=atoi(argv[1]);long long iters=atoll(argv[2]);rs=atoll(argv[3])*2654435761ULL+7;int mode=atoi(argv[4]);double T0=atof(argv[5]);
 if(mode==0)initrand();else initdih();
 build();best=total;memcpy(bestL,L,sizeof(L));
 for(int i=0;i<3*N;i++){int a=rndi(N),b=rndi(N);if(a!=b){int sw[MAXN],ns;rowpick(a,b,sw,&ns);applyRowSwap(a,b,sw,&ns);}}
 recompute_all:;
 total=fullscore();
 for(long long it=0;it<iters;it++){
  double frac=(double)it/(double)iters;double T=T0*pow(0.02/T0,frac);
  long long old=total;int sw[MAXN],ns=0;
  if(rndi(2)){int r1=rndi(N),r2=rndi(N);if(r1==r2)continue;rowpick(r1,r2,sw,&ns);if(!ns)continue;applyRowSwap(r1,r2,sw,&ns);
    long long nt=0;for(int r=0;r<N;r++)for(int s=r+1;s<N;s++)nt+=kk[r][s];
    double d=(double)(nt-old);
    if(d>=0||rndd()<exp(d/T)){total=nt;noteBest();}
    else{applyRowSwap(r1,r2,sw,&ns);}
  }else{int c1=rndi(N),c2=rndi(N);if(c1==c2)continue;colpick(c1,c2,sw,&ns);if(!ns)continue;applyColSwap(c1,c2,sw,&ns);
    long long nt=fullscore();double d=(double)(nt-old);
    if(d>=0||rndd()<exp(d/T)){total=nt;noteBest();}
    else{applyColSwap(c1,c2,sw,&ns);}
  }
 }
 printf("BEST %lld\n",best);memcpy(L,bestL,sizeof(L));printL();return 0;}
