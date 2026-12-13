#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int m;
static int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int shapes[8][7][2]; static int ns=0;
typedef struct{int c[7];}Pl;
static Pl*pls; static int npls;
static int *cst,*clst;
static int occ[400];
static int sol[100]; static int nsol=0;
static int cntv[400];
static int dfs(int depth){
  int bestc=-1,bestv=1<<30;
  for(int c=0;c<m*m;c++) if(!occ[c]){
    int v=0;
    for(int k=cst[c];k<cst[c+1];k++){Pl*p=&pls[clst[k]];int ok=1;for(int i=0;i<7;i++)if(occ[p->c[i]]){ok=0;break;}if(ok)v++;}
    cntv[c]=v;
    if(v<bestv){bestv=v;bestc=c;if(v==0)break;}
  }
  if(bestc<0){nsol=depth;return 1;}
  if(bestv==0)return 0;
  int cand[400],nc=0;
  for(int k=cst[bestc];k<cst[bestc+1];k++){Pl*p=&pls[clst[k]];int ok=1;for(int i=0;i<7;i++)if(occ[p->c[i]]){ok=0;break;}if(ok)cand[nc++]=clst[k];}
  for(int t=0;t<nc;t++){
    Pl*p=&pls[cand[t]];
    for(int i=0;i<7;i++)occ[p->c[i]]=1;
    sol[depth]=cand[t];
    if(dfs(depth+1))return 1;
    for(int i=0;i<7;i++)occ[p->c[i]]=0;
  }
  return 0;
}
int main(int argc,char**argv){
  m=atoi(argv[1]);
  int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
  for(int t=0;t<4;t++){
    for(int rf=0;rf<2;rf++){
      int s[7][2];
      for(int i=0;i<7;i++){s[i][0]=cur[i][0];s[i][1]=rf?-cur[i][1]:cur[i][1];}
      int mnx=99,mny=99; for(int i=0;i<7;i++){if(s[i][0]<mnx)mnx=s[i][0];if(s[i][1]<mny)mny=s[i][1];}
      for(int i=0;i<7;i++){s[i][0]-=mnx;s[i][1]-=mny;}
      int ok=1;
      for(int q=0;q<ns;q++){int same=1;for(int i=0;i<7;i++){int f=0;for(int j=0;j<7;j++)if(shapes[q][j][0]==s[i][0]&&shapes[q][j][1]==s[i][1]){f=1;break;}if(!f){same=0;break;}}if(same){ok=0;break;}}
      if(ok){for(int i=0;i<7;i++){shapes[ns][i][0]=s[i][0];shapes[ns][i][1]=s[i][1];}ns++;}
    }
    int nc2[7][2];for(int i=0;i<7;i++){nc2[i][0]=cur[i][1];nc2[i][1]=-cur[i][0];}
    memcpy(cur,nc2,sizeof(cur));
  }
  for(int i=0;i<ns;i++){fprintf(stderr,"shape %d:",i);for(int j=0;j<7;j++)fprintf(stderr," (%d,%d)",shapes[i][j][0],shapes[i][j][1]);fprintf(stderr,"\n");}
  npls=ns*m*m; pls=malloc(sizeof(Pl)*npls);
  int idx=0;
  for(int s=0;s<ns;s++)for(int dy=0;dy<m;dy++)for(int dx=0;dx<m;dx++){
    for(int i=0;i<7;i++)pls[idx].c[i]=((shapes[s][i][1]+dy)%m)*m+((shapes[s][i][0]+dx)%m);
    idx++;
  }
  cst=calloc(m*m+1,sizeof(int)); clst=malloc(sizeof(int)*npls*7);
  for(int p=0;p<npls;p++)for(int i=0;i<7;i++)cst[pls[p].c[i]+1]++;
  for(int i=0;i<m*m;i++)cst[i+1]+=cst[i];
  int*f=calloc(m*m,sizeof(int));
  for(int p=0;p<npls;p++)for(int i=0;i<7;i++){clst[cst[pls[p].c[i]]+f[pls[p].c[i]]++]=p;}
  memset(occ,0,sizeof(occ));
  if(dfs(0)){
    printf("TORUS %dx%d TILES with %d pieces\n",m,m,m*m/7);
    for(int i=0;i<nsol;i++){int t=sol[i];int s2=t/(m*m);int r=t%(m*m);printf("%d %d %d\n",s2,r/m,r%m);}
  } else printf("torus %d no\n",m);
  return 0;
}
