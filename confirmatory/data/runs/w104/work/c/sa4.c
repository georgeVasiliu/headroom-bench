#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define MX 24
int N; int L[MX][MX];
unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndint(int n){return (int)(rnd()%(unsigned long long)n);}
static inline double rndd(){return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
int fullI(){int tot=0;int p[MX];
  for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){
    for(int c=0;c<N;c++)p[L[r][c]]=L[s][c];
    for(int a=0;a<N;a++){int b=p[a];if(b>a&&p[b]==a)tot++;}}
  return tot;}
int isLatin(){int seen[MX];
  for(int i=0;i<N;i++){memset(seen,0,sizeof(int)*N);for(int j=0;j<N;j++){int v=L[i][j];if(v<0||v>=N||seen[v])return 0;seen[v]=1;}}
  for(int j=0;j<N;j++){memset(seen,0,sizeof(int)*N);for(int i=0;i<N;i++){int v=L[i][j];if(seen[v])return 0;seen[v]=1;}}
  return 1;}
void saveL(const char*fn){FILE*f=fopen(fn,"w");if(!f)return;for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%d%c",L[i][j],j==N-1?'\n':' ');}fclose(f);}
void loadL(const char*fn){FILE*f=fopen(fn,"r");if(!f){fprintf(stderr,"nofile %s\n",fn);exit(1);}
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){if(fscanf(f,"%d",&L[i][j])!=1){fprintf(stderr,"badfile\n");exit(1);}}fclose(f);}
int main(int argc,char**argv){
  N=atoi(argv[1]);const char*init=argv[2];double secs=atof(argv[3]);
  rs=strtoull(argv[4],0,10)*6364136223846793005ULL+1442695040888963407ULL;
  double T0=atof(argv[5]),T1=atof(argv[6]),pincl=atof(argv[7]);
  loadL(init);
  if(!isLatin()){fprintf(stderr,"init not latin\n");return 1;}
  int curI=fullI();int bestI=curI;char bf[256];sprintf(bf,"/work/c/b4_n%d_s%s.txt",N,argv[4]);
  saveL(bf);
  clock_t t0=clock();long long it=0;int cols[MX];
  while(1){it++;
    if((it&255)==0){if((double)(clock()-t0)/CLOCKS_PER_SEC>secs)break;}
    double frac=(double)(clock()-t0)/CLOCKS_PER_SEC/secs;if(frac>1)frac=1;
    double T=T0*pow(T1/T0,frac);
    int r1=rndint(N),r2=rndint(N);if(r1==r2)continue;
    int p[MX];for(int c=0;c<N;c++)p[L[r1][c]]=L[r2][c];
    int vis[MX];memset(vis,0,sizeof(int)*N);
    int csym[MX];int nsel=0;
    for(int a=0;a<N;a++){if(!vis[a]){int x=a;int take=(rndd()<pincl);while(!vis[x]){vis[x]=1;if(take)csym[nsel++]=x;x=p[x];}}}
    if(nsel==0){int a=rndint(N);int x=a;while(1){csym[nsel++]=x;x=p[x];if(x==a)break;}}
    int ok2=1;for(int i=0;i<nsel&&ok2;i++)if(csym[i]==L[r1][0]&&0)ok2=0;
    int nc=0;int sel[MX];memset(sel,0,sizeof(int)*N);
    for(int i=0;i<nsel;i++)sel[csym[i]]=1;
    for(int c=0;c<N;c++)if(sel[L[r1][c]])cols[nc++]=c;
    if(nc==0||nc==N)continue;
    for(int i=0;i<nc;i++){int c=cols[i];int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}
    int newI=fullI();int d=newI-curI;int acc;
    if(d>=0)acc=1;else acc=(rndd()<exp((double)d/T));
    if(acc){curI=newI;if(curI>bestI){bestI=curI;saveL(bf);}}
    else{for(int i=0;i<nc;i++){int c=cols[i];int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}}
  }
  int v=isLatin();int chk=fullI();
  printf("n=%d best=%d valid=%d final=%d iters=%lld\n",N,bestI,v,chk,it);
  if(chk>=bestI&&v)saveL(bf);
  return 0;}
