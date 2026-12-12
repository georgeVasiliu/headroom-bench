#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
static int D0,D1,D2,N;
#define MAXN 2000
static int nbr[MAXN][6],deg[MAXN];
static inline int vid(int x,int y,int z){return (x*D1+y)*D2+z;}
static void coord(int v,int*c){int z=v%D2;int t=v/D2;int y=t%D1;int x=t/D1;c[0]=x;c[1]=y;c[2]=z;}
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd64()%(unsigned long long)n);}
static inline double rndf(){return (rnd64()>>11)*(1.0/9007199254740992.0);}
static int inS[MAXN],d[MAXN];
static int e,ssize,n0,n1;
static int bestS[MAXN],bestn=0;
static const char*outfn;
static void build(void){N=D0*D1*D2;
  for(int v=0;v<N;v++){int c[3];coord(v,c);int k=0;
    for(int a=0;a<3;a++){ if(D2==1&&a==2)break; int dd=(a==0)?D0:((a==1)?D1:D2);
      int c2[3]={c[0],c[1],c[2]};c2[a]=(c[a]+1)%dd;nbr[v][k++]=vid(c2[0],c2[1],c2[2]);
      c2[a]=(c[a]-1+dd)%dd;nbr[v][k++]=vid(c2[0],c2[1],c2[2]);}
    deg[v]=k;}
}
static void save(void){
  int dd[MAXN];
  for(int v=0;v<N;v++){int k=0;if(bestS[v])for(int i=0;i<deg[v];i++)if(bestS[nbr[v][i]])k++;dd[v]=k;}
  int start=-1;
  for(int v=0;v<N;v++) if(bestS[v]&&dd[v]==1){start=v;break;}
  if(start<0)return;
  FILE*f=fopen(outfn,"w");
  int prev=-1,cur=start,cnt=0;
  while(cur>=0&&cnt<bestn){int c[3];coord(cur,c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);cnt++;
    int nx=-1;for(int i=0;i<deg[cur];i++){int w=nbr[cur][i];if(bestS[w]&&w!=prev){nx=w;break;}}
    prev=cur;cur=nx;}
  fclose(f);
}
/* are a,b connected inside S (maxdeg<=2)? */
static int conn(int a,int b){
  for(int s=0;s<deg[a];s++){
    int u=nbr[a][s]; if(!inS[u])continue;
    int prev=a,cur=u,steps=0;
    while(cur>=0&&steps++<N){
      if(cur==b)return 1;
      int nx=-1;
      for(int i=0;i<deg[cur];i++){int w=nbr[cur][i];if(inS[w]&&w!=prev){nx=w;break;}}
      prev=cur;cur=nx;
    }
  }
  return 0;
}
static inline void chg(int u,int dl){
  int o=d[u];
  if(o==0)n0--; else if(o==1)n1--;
  int nw=o+dl; d[u]=nw;
  if(nw==0)n0++; else if(nw==1)n1++;
}
int main(int argc,char**argv){
  D0=atoi(argv[1]);D1=atoi(argv[2]);D2=atoi(argv[3]);
  double tlim=atof(argv[4]); rs=strtoull(argv[5],0,10); if(!rs)rs=12345;
  outfn=argv[6]; double lam=argc>7?atof(argv[7]):2.0;
  double T0=argc>8?atof(argv[8]):2.0, Tend=argc>9?atof(argv[9]):0.15;
  long cyclelen=argc>10?atol(argv[10]):300000;
  build();
  for(int i=0;i<N;i++){inS[i]=0;d[i]=0;}
  e=0;ssize=0;n0=0;n1=0;
  clock_t t0=clock();
  long it=0;
  while(1){
    if((it&8191)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim)break; }
    it++;
    long ph=it%cyclelen; double frac=(double)ph/cyclelen;
    double T=T0*pow(Tend/T0,frac);
    int v;
    if(ssize>0&&rndf()<0.85){ int u=-1; int tries=0;
      while(u<0&&tries++<20){int t=rndi(N);if(inS[t])u=t;}
      if(u<0)v=rndi(N); else v=nbr[u][rndi(deg[u])];
    } else v=rndi(N);
    int curdev=e-(ssize-1); if(curdev<0)curdev=-curdev;
    if(!inS[v]){
      int k=0,dex=0,n1i=-1,n2i=-1;
      for(int i=0;i<deg[v];i++){int u=nbr[v][i];if(inS[u]){k++;if(d[u]>=2)dex++;if(n1i<0)n1i=u;else n2i=u;}}
      if(k>2)continue;
      if(k==2&&conn(n1i,n2i))continue;   /* would close a cycle */
      int ne=e+k,ns=ssize+1;int nd=ne-(ns-1);if(nd<0)nd=-nd;
      int dpen=dex+nd-curdev;
      int delta=1-(int)lround(lam*dpen);
      if(delta>=0||rndf()<exp(delta/T)){
        for(int i=0;i<deg[v];i++){int u=nbr[v][i];if(inS[u])chg(u,1);}
        inS[v]=1;d[v]=k;if(k==0)n0++;else if(k==1)n1++;
        e=ne;ssize=ns;
      }
    } else {
      int k=d[v],dex=-(k>2?k-2:0);
      for(int i=0;i<deg[v];i++){int u=nbr[v][i];if(inS[u]&&d[u]-1>=2)dex--;}
      int ne=e-k,ns=ssize-1;int nd=ne-(ns-1);if(nd<0)nd=-nd;
      int dpen=dex+nd-curdev;
      int delta=-1-(int)lround(lam*dpen);
      if(delta>=0||rndf()<exp(delta/T)){
        if(k==0)n0--;else if(k==1)n1--;
        inS[v]=0;d[v]=0;
        for(int i=0;i<deg[v];i++){int u=nbr[v][i];if(inS[u])chg(u,-1);}
        e=ne;ssize=ns;
      }
    }
    if((it%2000000)==0)fprintf(stderr,"it=%ld ssize=%d bestn=%d e=%d n0=%d n1=%d\n",it,ssize,bestn,e,n0,n1);
    if(ssize>bestn&&n0==0&&n1==2&&e==ssize-1){
      int ok=1;for(int i=0;i<N;i++)if(inS[i]&&d[i]>2){ok=0;break;}
      {int e2=0,cnt=0,mx=0,n1b=0;
       for(int i=0;i<N;i++){if(!inS[i])continue;cnt++;int k=0;for(int j=0;j<deg[i];j++)if(inS[nbr[i][j]])k++;e2+=k;if(k>mx)mx=k;if(k==1)n1b++;}
       e2/=2;
       if(cnt!=ssize||e2!=e||n1b!=n1||mx>2){fprintf(stderr,"MISMATCH cnt=%d ssize=%d e2=%d e=%d n1b=%d n1=%d mx=%d\n",cnt,ssize,e2,e,n1b,n1,mx);}
       ok=ok&&(cnt==ssize&&e2==e&&n1b==n1&&mx<=2);}
      if(ok){int q[MAXN],qh=0,qt=0,vis=0,st=-1;static int seen[MAXN];
       for(int i=0;i<N;i++)if(inS[i]){st=i;break;}
       if(st>=0){for(int i=0;i<N;i++)seen[i]=0;q[qt++]=st;seen[st]=1;vis=1;
        while(qh<qt){int u=q[qh++];for(int j=0;j<deg[u];j++){int w=nbr[u][j];if(inS[w]&&!seen[w]){seen[w]=1;vis++;q[qt++]=w;}}}
        if(vis!=ssize)ok=0;}
      }
      if(!ok)continue;
      bestn=ssize;memcpy(bestS,inS,sizeof(int)*N);save();
      fprintf(stderr,"best %d (it %ld)\n",bestn,it);
    }
  }
  fprintf(stderr,"final best %d it %ld\n",bestn,it);
  return 0;
}
