#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 47
#define NN (N*N)
unsigned char board[NN];
int pcells[20000][7]; int pstart[NN+1]; int plist[20000]; int pn=0;
int SHP[8][7][2]; int nsh=0;
int bestcnt=0; int bestsol[400];
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
void normshape(int c[7][2]){int mx=999,my=999;for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(int i=0;i<7;i++){c[i][0]-=mx;c[i][1]-=my;}
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(c[j][0]<c[i][0]||(c[j][0]==c[i][0]&&c[j][1]<c[i][1])){int t=c[i][0];c[i][0]=c[j][0];c[j][0]=t;t=c[i][1];c[i][1]=c[j][1];c[j][1]=t;}}
int eqs(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
void build(){
  int cur[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cand[16][7][2];int nc=0;
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}
    int t[7][2];for(int i=0;i<7;i++){t[i][0]=cur[i][0];t[i][1]=cur[i][1];}normshape(t);
    int dup=0;for(int i=0;i<nc;i++)if(eqs(cand[i],t))dup=1;if(!dup){memcpy(cand[nc],t,sizeof t);nc++;}
    int u[7][2];for(int i=0;i<7;i++){u[i][0]=-cur[i][0];u[i][1]=cur[i][1];}normshape(u);
    dup=0;for(int i=0;i<nc;i++)if(eqs(cand[i],u))dup=1;if(!dup){memcpy(cand[nc],u,sizeof u);nc++;}
  }
  nsh=nc;int tmpmin[20000];pn=0;
  for(int s=0;s<nsh;s++){int w=0,h=0;
    for(int i=0;i<7;i++){if(cand[s][i][0]+1>w)w=cand[s][i][0]+1;if(cand[s][i][1]+1>h)h=cand[s][i][1]+1;}
    for(int ox=0;ox+w<=N;ox++)for(int oy=0;oy+h<=N;oy++){int mn=NN;
      for(int i=0;i<7;i++){int x=ox+cand[s][i][0],y=oy+cand[s][i][1];int id=y*N+x;pcells[pn][i]=id;if(id<mn)mn=id;}
      tmpmin[pn]=mn;pn++;}}
  for(int i=1;i<pn;i++){int j=i;while(j>0&&tmpmin[j-1]>tmpmin[j]){int t=tmpmin[j];tmpmin[j]=tmpmin[j-1];tmpmin[j-1]=t;int tm[7];memcpy(tm,pcells[j],sizeof tm);memcpy(pcells[j],pcells[j-1],sizeof tm);memcpy(pcells[j-1],tm,sizeof tm);j--;}}
  int idx=0;for(int c=0;c<=NN;c++){pstart[c]=idx;while(idx<pn&&tmpmin[idx]==c){plist[idx]=idx;idx++;}}
}
int sol[400];
int run(){
  memset(board,0,NN);
  int np=0;
  for(int p=0;p<NN;p++){
    if(board[p])continue;
    int s=pstart[p],e=pstart[p+1];
    // collect valid
    int cands[64]; int nc2=0;
    for(int ii=s;ii<e&&nc2<64;ii++){int pi=plist[ii];int*c=pcells[pi];int ok=1;
      for(int j=0;j<7;j++)if(board[c[j]]){ok=0;break;}
      if(ok)cands[nc2++]=pi;}
    if(nc2==0){board[p]=2;continue;}
    int pick=cands[rnd64()%nc2];
    for(int j=0;j<7;j++)board[pcells[pick][j]]=1;
    sol[np++]=pick;
  }
  return np;
}
int main(int argc,char**argv){
  double tl=atof(argv[1]);
  build();
  clock_t t0=clock();
  long long it=0;
  while(1){
    rs=rs*6364136223846793005ULL+1442695040888963407ULL;
    if((it&1023)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tl) break;
    int k=run();
    if(k>bestcnt){bestcnt=k;memcpy(bestsol,sol,k*sizeof(int));fprintf(stderr,"iter %lld best %d\n",it,bestcnt);}
    it++;
  }
  fprintf(stderr,"done iters=%lld best=%d\n",it,bestcnt);
  FILE*f=fopen("greedy_best.txt","w");
  for(int i=0;i<bestcnt;i++){for(int j=0;j<7;j++)fprintf(f,"%d %d ",pcells[bestsol[i]][j]%N,pcells[bestsol[i]][j]/N);fprintf(f,"\n");}
  fclose(f);
  return 0;
}
