#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int N,P;
int *tri; int nt=0;
int **tl; int *tcnt;
int inS[64]; int best=0; int bestmask[64];
// DFS: choose vertex with max degree among remaining? simple: branch on vertex index
int curcnt;
void dfs(int pos,int cnt){
  if(cnt+P-pos<=best) return;
  if(pos==P){ if(cnt>best){best=cnt;memcpy(bestmask,inS,sizeof(inS));} return; }
  // include pos if feasible
  int ok=1;
  for(int k=0;k<tcnt[pos];k++){int t=tl[pos][k];int a=tri[3*t],b=tri[3*t+1],c=tri[3*t+2];
     int mx = a>b?(a>c?a:c):(b>c?b:c);
     if(mx!=pos)continue;
     // check other two
     if(inS[a]&&inS[b]&&inS[c]){ok=0;break;}
     if(a!=pos&&b!=pos&&inS[a]&&inS[b]){ok=0;break;}
     if(a!=pos&&c!=pos&&inS[a]&&inS[c]){ok=0;break;}
     if(b!=pos&&c!=pos&&inS[b]&&inS[c]){ok=0;break;}
  }
  if(ok){inS[pos]=1;dfs(pos+1,cnt+1);inS[pos]=0;}
  dfs(pos+1,cnt);
}
int main(int argc,char**argv){
  N=atoi(argv[1]);P=N*N;
  int cap=P*400;int*arr=malloc(sizeof(int)*3*cap);int na=0;
  for(int x=0;x<N;x++)for(int y=0;y<N;y++)for(int dx=-N;dx<=N;dx++)for(int dy=-N;dy<=N;dy++){
    if(!dx&&!dy)continue;int cx=x+3*dx,cy=y+3*dy;
    if(cx<0||cx>=N||cy<0||cy>=N)continue;
    int a=x*N+y,b=(x+dx)*N+(y+dy),c=cx*N+cy;
    int t[3]={a,b,c};for(int i=0;i<3;i++)for(int j=i+1;j<3;j++)if(t[j]<t[i]){int z=t[i];t[i]=t[j];t[j]=z;}
    arr[na++]=t[0];arr[na++]=t[1];arr[na++]=t[2];
  }
  int m=na/3;tri=malloc(sizeof(int)*3*m);nt=0;
  // sort/dedup via simple loop (m small)
  for(int i=0;i<m;i++){
    int dup=0; for(int j=0;j<nt;j++) if(tri[3*j]==arr[3*i]&&tri[3*j+1]==arr[3*i+1]&&tri[3*j+2]==arr[3*i+2]){dup=1;break;}
    if(!dup){tri[3*nt]=arr[3*i];tri[3*nt+1]=arr[3*i+1];tri[3*nt+2]=arr[3*i+2];nt++;}
  }
  tcnt=calloc(P,sizeof(int));
  for(int t=0;t<nt;t++)for(int i=0;i<3;i++)tcnt[tri[3*t+i]]++;
  tl=malloc(sizeof(int*)*P);int*pool=malloc(sizeof(int)*3*nt);int off=0;
  for(int p=0;p<P;p++){tl[p]=pool+off;off+=tcnt[p];}
  int*fill=calloc(P,sizeof(int));
  for(int t=0;t<nt;t++)for(int i=0;i<3;i++){int p=tri[3*t+i];tl[p][fill[p]++]=t;}
  memset(inS,0,sizeof(inS));
  dfs(0,0);
  printf("N=%d nt=%d EXACT max=%d\n",N,nt,best);
  for(int y=0;y<N;y++){for(int x=0;x<N;x++)putchar(bestmask[x*N+y]?'#':'.');putchar('\n');}
  return 0;
}
