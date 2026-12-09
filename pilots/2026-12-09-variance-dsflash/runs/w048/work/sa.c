#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 20
static int S[N][N],IV[N][N],CN[N][N],total;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
static inline double ur(){return (xr()>>11)*(1.0/9007199254740992.0);}
static int pc(int a,int b){int pi[N],c,k=0;for(c=0;c<N;c++)pi[c]=IV[a][S[b][c]];
 for(c=0;c<N;c++){int p=pi[c];if(p!=c&&pi[p]==c)k++;}return k>>1;}
static void setup(){for(int r=0;r<N;r++)for(int c=0;c<N;c++)IV[r][S[r][c]]=c;total=0;
 for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){CN[i][j]=pc(i,j);total+=CN[i][j];}}
static void load(const char*fn){FILE*f=fopen(fn,"r");for(int r=0;r<N;r++)for(int c=0;c<N;c++)if(fscanf(f,"%d",&S[r][c])!=1){fprintf(stderr,"bad\n");exit(1);}fclose(f);}
static void save(const char*fn){FILE*f=fopen(fn,"w");for(int r=0;r<N;r++){for(int c=0;c<N;c++)fprintf(f,c?" %d":"%d",S[r][c]);fprintf(f,"\n");}fclose(f);}
static void shuf(int*a,int n){for(int i=n-1;i>0;i--){int j=rnd(i+1),t=a[i];a[i]=a[j];a[j]=t;}}
int main(int argc,char**argv){
 const char*init=argv[1];const char*out=argv[2];
 double T0=atof(argv[3]),T1=atof(argv[4]);long moves=atol(argv[5]);
 if(argc>6)rs=strtoull(argv[6],0,10);
 load(init);setup();
 int best[N][N],bt=total;memcpy(best,S,sizeof S);
 double T=T0;long acc=0;
 for(long it=0;it<moves;it++){
   if((it&1023)==0){double frac=(double)it/moves;T=T0*pow(T1/T0,frac);}
   int r1=rnd(N),r2=rnd(N);if(r1==r2){continue;}if(r1>r2){int t=r1;r1=r2;r2=t;}
   int pi[N],c;for(c=0;c<N;c++)pi[c]=IV[r1][S[r2][c]];
   int seen[N];memset(seen,0,sizeof seen);int cyc[N][N],cl[64],nc=0;
   for(c=0;c<N;c++)if(!seen[c]){int st=c,cur=c,len=0,tmp[N];
     do{tmp[len++]=cur;seen[cur]=1;cur=pi[cur];}while(cur!=st&&len<N);
     if(len>=2){memcpy(cyc[nc],tmp,len*sizeof(int));cl[nc]=len;nc++;}}
   if(!nc)continue;
   int pick=rnd(nc),len=cl[pick];
   int nv[N];int d=0;
   // apply swap
   for(int i=0;i<len;i++){int cc=cyc[pick][i];int t=S[r1][cc];S[r1][cc]=S[r2][cc];S[r2][cc]=t;}
   for(c=0;c<N;c++){IV[r1][S[r1][c]]=c;IV[r2][S[r2][c]]=c;}
   for(int r=0;r<N;r++){if(r==r1||r==r2)continue;
     int a=r<r1?r:r1,b=r<r1?r1:r;nv[r]=pc(a,b);}
   int v12=pc(r1,r2);
   for(int r=0;r<N;r++){if(r==r1||r==r2)continue;int a=r<r1?r:r1,b=r<r1?r1:r;d+=nv[r]-CN[a][b];
     a=r<r2?r:r2;b=r<r2?r2:r;d+=nv[r]-CN[a][b];}
   d+=v12-CN[r1][r2];
   if(it<15)fprintf(stderr,"it %ld r %d %d len %d d %d tot %d\n",it,r1,r2,len,d,total);int take=0;
   if(d>=0)take=1;else if(ur()<exp(d/T))take=1;
   if(take){acc++;
     for(int r=0;r<N;r++){if(r==r1||r==r2)continue;int a=r<r1?r:r1,b=r<r1?r1:r;CN[a][b]=nv[r];
       a=r<r2?r:r2;b=r<r2?r2:r;CN[a][b]=nv[r];}
     CN[r1][r2]=v12;total+=d;
     if(total>bt){bt=total;memcpy(best,S,sizeof S);if(bt%5==0||1)save(out);}
   } else {
     for(int i=0;i<len;i++){int cc=cyc[pick][i];int t=S[r1][cc];S[r1][cc]=S[r2][cc];S[r2][cc]=t;}
     for(c=0;c<N;c++){IV[r1][S[r1][c]]=c;IV[r2][S[r2][c]]=c;}
   }
 }
 save(out);memcpy(S,best,sizeof S);save(out);
 printf("final %d best %d acc %ld\n",total,bt,acc);
 return 0;}
