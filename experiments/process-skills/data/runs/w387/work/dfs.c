#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int D0,D1,D2,NV;
static int *nbr;
#define NB(i,k) nbr[(i)*6+(k)]
static unsigned char *used,*cnt;
static int freec,best;
static int *path,*bestPath;
static long long nodes;
static double tlimit;
static clock_t t0;
static int cands[64][6];
static int ncand[64];
static int nbrfree(int u,int skip){int o=0;for(int j=0;j<6;j++){int w=NB(u,j);if(w!=skip&&!used[w]&&cnt[w]==0)o++;}return o;}
static void dfs(int len){
  nodes++;
  if(len>best){best=len;memcpy(bestPath,path,4*len);fprintf(stderr,"best %d\n",best);}
  if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit)return;
  if(len+freec<=best)return;
  int e=path[len-1];
  int c[6],n=0;
  for(int j=0;j<6;j++){int u=NB(e,j);if(!used[u]&&cnt[u]==1)c[n++]=u;}
  if(!n)return;
  int ord[6],key[6];
  for(int i=0;i<n;i++){key[i]=nbrfree(c[i],e);ord[i]=i;}
  for(int i=1;i<n;i++){int k=ord[i],j=i-1;while(j>=0&&key[ord[j]]>key[k]){ord[j+1]=ord[j];j--;}ord[j+1]=k;}
  for(int i=0;i<n;i++){
    int u=c[ord[i]];
    used[u]=1;int saved=0;
    for(int k=0;k<6;k++){int w=NB(u,k);if(cnt[w]==0){freec--;saved|=1;}cnt[w]++;}
    cnt[u]=1;
    path[len]=u;
    dfs(len+1);
    for(int k=0;k<6;k++){int w=NB(u,k);cnt[w]--;if(cnt[w]==0)freec++;}
    used[u]=0;
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit)return;
    if(len+freec<=best)return;
  }
}
int main(int argc,char**argv){
  D0=atoi(argv[1]);D1=atoi(argv[2]);D2=atoi(argv[3]);tlimit=atof(argv[4]);
  NV=D0*D1*D2;
  nbr=malloc(sizeof(int)*6*NV);
  int DD[3]={D0,D1,D2};
  for(int x=0;x<D0;x++)for(int y=0;y<D1;y++)for(int z=0;z<D2;z++){
    int v=(x*D1+y)*D2+z;int k=0;
    for(int d=0;d<3;d++)for(int s=-1;s<=1;s+=2){
      int w[3]={x,y,z};w[d]=(w[d]+s+DD[d])%DD[d];
      nbr[v*6+k++]=(w[0]*D1+w[1])*D2+w[2];
    }
  }
  used=calloc(NV,1);cnt=calloc(NV,1);
  path=malloc(4*(NV+2));bestPath=malloc(4*(NV+2));
  best=0;
  t0=clock();
  /* fix start vertex 0 (vertex-transitive) */
  used[0]=1;for(int i=0;i<6;i++)cnt[NB(0,i)]=1;cnt[0]=1;
  freec=NV-1-6;path[0]=0;
  dfs(1);
  fprintf(stderr,"exact best=%d NV=%d nodes=%lld\n",best,NV,nodes);
  FILE*f=fopen("/work/exact.txt","w");
  for(int i=0;i<best;i++){int v=bestPath[i];fprintf(f,"%d %d %d\n",v/(D1*D2),(v/D2)%D1,v%D2);}
  fclose(f);
  return 0;
}
