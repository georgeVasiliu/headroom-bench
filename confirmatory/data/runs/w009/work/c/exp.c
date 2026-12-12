#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <time.h>
#define DX 7
#define DY 8
#define DZ 9
#define N (DX*DY*DZ)
static int dim[3]={DX,DY,DZ};
static inline int vid(int x,int y,int z){return (x*DY+y)*DZ+z;}
static inline void dec(int v,int*c){c[0]=v/(DY*DZ);c[1]=(v/DZ)%DY;c[2]=v%DZ;}
static int nb[3][N][2];
static void build(){for(int v=0;v<N;v++){int c[3];dec(v,c);for(int k=0;k<3;k++){int t=c[k];c[k]=(t+1)%dim[k];nb[k][v][0]=vid(c[0],c[1],c[2]);c[k]=(t-1+dim[k])%dim[k];nb[k][v][1]=vid(c[0],c[1],c[2]);c[k]=t;}}}
static char inpath[N];
static int path[N],bestpath[N];
static int bestlen=0;
static long nodes,nodebudget;
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long rnd(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int valid(int v,int prev){
 if(inpath[v])return 0;
 for(int k=0;k<3;k++)for(int e=0;e<2;e++){int u=nb[k][v][e];if(u!=prev&&inpath[u])return 0;}
 return 1;
}
static int onwards(int v,int prev){
 int cnt=0;
 for(int k=0;k<3;k++)for(int e=0;e<2;e++){int u=nb[k][v][e];if(u!=prev&&valid(u,v))cnt++;}
 return cnt;
}
static int hist[N+1];
static void dfs(int depth){
 if(depth>bestlen){bestlen=depth;memcpy(bestpath,path,sizeof(int)*depth);}
 if(nodes++>nodebudget)return;
 int v=path[depth-1],prev=(depth>1)?path[depth-2]:-1;
 int cand[6],cn=0;
 for(int k=0;k<3;k++)for(int e=0;e<2;e++){int u=nb[k][v][e];if(valid(u,v))cand[cn++]=u;}
 for(int i=cn-1;i>0;i--){int j=rnd()%(i+1);int t=cand[i];cand[i]=cand[j];cand[j]=t;}
 int sc[6];
 for(int i=0;i<cn;i++)sc[i]=onwards(cand[i],v);
 for(int i=1;i<cn;i++){int t=cand[i],s=sc[i],j=i-1;while(j>=0&&sc[j]>s){cand[j+1]=cand[j];sc[j+1]=sc[j];j--;}cand[j+1]=t;sc[j+1]=s;}
 for(int i=0;i<cn;i++){
  path[depth]=cand[i];inpath[cand[i]]=1;
  dfs(depth+1);
  inpath[cand[i]]=0;
  if(nodes>nodebudget)return;
 }
}
int main(int argc,char**argv){
 build();
 double tlimit=argc>1?atof(argv[1]):10.0;
 nodebudget=argc>2?atol(argv[2]):1000;
 int startmode=argc>3?atoi(argv[3]):0;
 clock_t t0=clock();
 long it=0;
 while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
  it++;
  memset(inpath,0,sizeof inpath);
  int v=rnd()%N; path[0]=v;inpath[v]=1;
  nodes=0;
  dfs(1);
  hist[bestlen]++;
 }
 fprintf(stderr,"iters=%ld best=%d\n",it,bestlen);
 printf("best=%d\n",bestlen);
 FILE*f=fopen("/work/c/best.txt","w");
 for(int i=0;i<bestlen;i++){int c[3];dec(bestpath[i],c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);}
 fclose(f);
 return 0;
}
