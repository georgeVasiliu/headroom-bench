#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define MAXN 64
int n,L[MAXN][MAXN],pos[MAXN][MAXN],posc[MAXN][MAXN],vis[MAXN],cycStart[MAXN],ncyc,cycCols[MAXN],cycLen;
long long total,bestS=-1;
int best[MAXN][MAXN];
unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int ri(int m){return (int)(rnd()%(unsigned long long)m);}
static inline double rd(){return (double)(rnd()>>11)/9007199254740992.0;}
int pairt(int i,int j){int cnt=0;for(int c=0;c<n;c++){int c2=pos[j][L[i][c]];if(pos[j][L[i][c2]]==c)cnt++;}return cnt>>1;}
void rebuild(){for(int r=0;r<n;r++)for(int c=0;c<n;c++){pos[r][L[r][c]]=c;posc[c][L[r][c]]=r;}
  total=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)total+=pairt(i,j);}
void save(const char*fn){FILE*f=fopen(fn,"w");for(int r=0;r<n;r++){for(int c=0;c<n;c++){if(c)fputc(' ',f);fprintf(f,"%d",L[r][c]);}fputc('\n',f);}fclose(f);}
int main(int argc,char**argv){
  n=atoi(argv[1]);rs=strtoull(argv[2],0,10);long long iters=atoll(argv[3]);
  double T0=atof(argv[4]),T1=atof(argv[5]);int mode=atoi(argv[6]);const char*out=argv[7];
  if(mode==0){for(int r=0;r<n;r++)for(int c=0;c<n;c++)L[r][c]=(r+c)%n;}
  else if(mode==1){int m=n/2;for(int r=0;r<n;r++)for(int c=0;c<n;c++){int a=r>>1,b=r&1,cc=c>>1,d=c&1;
    int s=(b?((cc*(m-1))%m):cc);s=(a+s)%m;L[r][c]=s*2+(b^d);}}
  else{FILE*f=fopen(argv[8],"r");for(int r=0;r<n;r++)for(int c=0;c<n;c++)if(fscanf(f,"%d",&L[r][c])!=1)return 1;fclose(f);}
  rebuild();bestS=total;for(int r=0;r<n;r++)for(int c=0;c<n;c++)best[r][c]=L[r][c];
  long long cur=total;
  for(long long it=0;it<iters;it++){
    double T=T0*pow(T1/T0,(double)(it%2000000)/2000000.0);
    int mv=ri(2),a=ri(n),b=ri(n);if(a==b)continue;
    if(mv==0){
      for(int c=0;c<n;c++)vis[c]=0;ncyc=0;
      for(int c=0;c<n;c++)if(!vis[c]){int len=0,x=c;while(!vis[x]){vis[x]=1;x=pos[b][L[a][x]];len++;}if(len>=2)cycStart[ncyc++]=c;}
      if(!ncyc)continue;
      int st=cycStart[ri(ncyc)];cycLen=0;int x=st;
      do{cycCols[cycLen++]=x;x=pos[b][L[a][x]];}while(x!=st);
      for(int t=0;t<cycLen;t++){int y=cycCols[t],s1=L[a][y],s2=L[b][y];L[a][y]=s2;L[b][y]=s1;}
    } else {
      for(int r=0;r<n;r++)vis[r]=0;ncyc=0;
      for(int r=0;r<n;r++)if(!vis[r]){int len=0,x=r;while(!vis[x]){vis[x]=1;x=posc[L[x][a]][b];len++;}if(len>=2)cycStart[ncyc++]=r;}
      if(!ncyc)continue;
      int st=cycStart[ri(ncyc)];cycLen=0;int x=st;
      do{cycCols[cycLen++]=x;x=posc[L[x][a]][b];}while(x!=st);
      for(int t=0;t<cycLen;t++){int r=cycCols[t],s1=L[r][a],s2=L[r][b];L[r][a]=s2;L[r][b]=s1;}
    }
    rebuild();
    if(total<cur && !(rd()<exp((double)(total-cur)/T))){
      /* undo: reapply same swap then rebuild */
      if(mv==0){for(int t=0;t<cycLen;t++){int y=cycCols[t],s1=L[a][y],s2=L[b][y];L[a][y]=s2;L[b][y]=s1;}}
      else{for(int t=0;t<cycLen;t++){int r=cycCols[t],s1=L[r][a],s2=L[r][b];L[r][a]=s2;L[r][b]=s1;}}
      rebuild();continue;
    }
    cur=total;
    if(cur>bestS){bestS=cur;for(int r=0;r<n;r++)for(int c=0;c<n;c++)best[r][c]=L[r][c];save(out);fprintf(stderr,"%lld@%lld\n",bestS,it);}
  }
  printf("%lld\n",bestS);return 0;
}
