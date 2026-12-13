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
static int e,ssize;
static double lam=2.0;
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
  /* reconstruct order by walking the induced path */
  int dd[MAXN];
  for(int v=0;v<N;v++){int k=0;if(bestS[v])for(int i=0;i<deg[v];i++)if(bestS[nbr[v][i]])k++;dd[v]=k;}
  int start=-1;
  for(int v=0;v<N;v++) if(bestS[v]&&dd[v]==1){start=v;break;}
  if(start<0){ for(int v=0;v<N;v++) if(bestS[v]){start=v;break;} }
  FILE*f=fopen(outfn,"w");
  int prev=-1,cur=start,cnt=0;
  while(cur>=0&&cnt<bestn){int c[3];coord(cur,c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);cnt++;
    int nx=-1;for(int i=0;i<deg[cur];i++){int w=nbr[cur][i];if(bestS[w]&&w!=prev){nx=w;break;}}
    prev=cur;cur=nx;}
  fclose(f);
}
int main(int argc,char**argv){
  D0=atoi(argv[1]);D1=atoi(argv[2]);D2=atoi(argv[3]);
  double tlim=atof(argv[4]); rs=strtoull(argv[5],0,10); if(!rs)rs=12345;
  outfn=argv[6]; if(argc>7)lam=atof(argv[7]);
  build();
  for(int i=0;i<N;i++){inS[i]=0;d[i]=0;}
  e=0;ssize=0;
  clock_t t0=clock();
  long it=0,lastimp=0;
  double T0=2.0,Tend=0.15;
  int cyclelen=400000;
  while(1){
    if((it&8191)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim)break; }
    it++;
    /* temperature with reheat cycles */
    long ph=it%cyclelen; double frac=(double)ph/cyclelen;
    double T=T0*pow(Tend/T0,frac);
    int v=rndi(N);
    int delta;
    int curdev=e-(ssize-1); if(curdev<0)curdev=-curdev;
    if(!inS[v]){
      int k=0,dex=0;
      for(int i=0;i<deg[v];i++){int u=nbr[v][i];if(inS[u]){k++;if(d[u]>=2)dex++;}}
      if(k>2)dex+=k-2;
      int ne=e+k,ns=ssize+1;int nd=ne-(ns-1);if(nd<0)nd=-nd;
      int dpen=dex+nd-curdev;
      delta=1-(int)lround(lam*dpen);
      if(delta>=0||rndf()<exp(delta/T)){
        inS[v]=1;for(int i=0;i<deg[v];i++){int u=nbr[v][i];if(inS[u])d[u]++;}
        d[v]=k;e=ne;ssize=ns;
      }
    } else {
      int k=d[v],dex=-(k>2?k-2:0);
      for(int i=0;i<deg[v];i++){int u=nbr[v][i];if(inS[u]&&d[u]-1>=2)dex--;}
      int ne=e-k,ns=ssize-1;int nd=ne-(ns-1);if(nd<0)nd=-nd;
      int dpen=dex+nd-curdev;
      delta=-1-(int)lround(lam*dpen);
      if(delta>=0||rndf()<exp(delta/T)){
        inS[v]=0;for(int i=0;i<deg[v];i++){int u=nbr[v][i];if(inS[u])d[u]--;}
        d[v]=0;e=ne;ssize=ns;
      }
    }
    /* check feasibility */
    if(ssize>bestn){
      int ok=1;
      for(int i=0;i<N;i++) if(inS[i]&&d[i]>2){ok=0;break;}
      if(ok&&e==ssize-1){
        bestn=ssize;memcpy(bestS,inS,sizeof(int)*N);save();
        fprintf(stderr,"best %d (it %ld)\n",bestn,it);lastimp=it;
      }
    }
  }
  fprintf(stderr,"final best %d it %ld\n",bestn,it);
  save();
  return 0;
}
