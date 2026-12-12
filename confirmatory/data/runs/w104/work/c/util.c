#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXN 20
int N; int L[MAXN][MAXN];
int Icount(int*A){int t=0;int p[MAXN];for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){for(int c=0;c<N;c++)p[A[r*N+c]]=A[s*N+c];for(int a=0;a<N;a++){int b=p[a];if(b>a&&p[b]==a)t++;}}return t;}
int IcountL(int A[MAXN][MAXN]){int t=0;int p[MAXN];for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){for(int c=0;c<N;c++)p[A[r][c]]=A[s][c];for(int a=0;a<N;a++){int b=p[a];if(b>a&&p[b]==a)t++;}}return t;}
unsigned long long rs=12345;
unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
int rndint(int n){return (int)(rnd()%(unsigned long long)n);}
int match(int row,int*mat,int*used,int*colval){ // assign symbols to columns: mat[c]=symbol, colval[c][sym] used?
  if(row==N)return 1;
  return 0;
}
// simple: random latin square via row-by-row perfect matching (Kuhn)
int adj[MAXN][MAXN],mt[MAXN],vis[MAXN];
int tryk(int u){for(int v=0;v<N;v++)if(adj[u][v]&&!vis[v]){vis[v]=1;if(mt[v]<0||tryk(mt[v])){mt[v]=u;return 1;}}return 0;}
void genRandomLS(){
  // columnUsed[c][sym]
  static int cu[MAXN][MAXN];
  memset(cu,0,sizeof(cu));
  for(int r=0;r<N;r++){
    // bipartite: symbols u -> columns v allowed if !cu[v][u]
    for(int u=0;u<N;u++)for(int v=0;v<N;v++)adj[u][v]=!cu[v][u];
    for(int v=0;v<N;v++)mt[v]=-1;
    int ok=1;
    // random order
    for(int u=0;u<N;u++){
      for(int i=0;i<N;i++)vis[i]=0;
      if(!tryk(u)){ok=0;break;}
    }
    if(!ok){ // retry with shuffle: fallback: use permutation search
      // try again up to many times with randomized adj order
      int tries=0;
      while(!ok&&tries<200){
        tries++;
        for(int u=0;u<N;u++)for(int v=0;v<N;v++)adj[u][v]=!cu[v][u];
        for(int v=0;v<N;v++)mt[v]=-1;ok=1;
        int ord[MAXN];for(int i=0;i<N;i++)ord[i]=i;
        for(int i=N-1;i>0;i--){int j=rndint(i+1);int t=ord[i];ord[i]=ord[j];ord[j]=t;}
        for(int ii=0;ii<N;ii++){int u=ord[ii];for(int i=0;i<N;i++)vis[i]=0;if(!tryk(u)){ok=0;break;}}
      }
      if(!ok){fprintf(stderr,"gen failed\n");exit(1);}
    }
    for(int v=0;v<N;v++){int u=mt[v];L[r][v]=u;cu[v][u]=1;}
  }
}
void saveL(const char*fn){FILE*f=fopen(fn,"w");for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%d%c",L[i][j],j==N-1?'\n':' ');}fclose(f);}
void loadL(const char*fn){FILE*f=fopen(fn,"r");if(!f){fprintf(stderr,"nofile %s\n",fn);exit(1);}for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(fscanf(f,"%d",&L[i][j])!=1){fprintf(stderr,"bad\n");exit(1);}fclose(f);}
int B[MAXN][MAXN],F[MAXN][MAXN];
int main(int argc,char**argv){
  if(!strcmp(argv[1],"gen")){N=atoi(argv[2]);rs=strtoull(argv[3],0,10)*777771+1;genRandomLS();saveL(argv[4]);printf("gen I=%d\n",IcountL(L));}
  else if(!strcmp(argv[1],"inflate")){ // inflate basefile fiberfile outfile
    N=20; loadL(argv[2]); memcpy(B,L,sizeof(L)); int m=N; int k=atoi(argv[5]);
    N=k; loadL(argv[3]); memcpy(F,L,sizeof(L)); N=20;
    for(int a=0;a<k;a++)for(int i=0;i<m;i++)for(int b=0;b<k;b++)for(int j=0;j<m;j++)
      L[a*m+i][b*m+j]=F[a][b]*m+B[i][j];
    saveL(argv[4]); printf("inflate I=%d\n",IcountL(L));
  }
  else if(!strcmp(argv[1],"score")){N=atoi(argv[2]);loadL(argv[3]);printf("%d\n",IcountL(L));}
  return 0;
}
