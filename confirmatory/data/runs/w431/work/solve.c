#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
static const int PX[7]={0,0,0,0,1,2,2}, PY[7]={0,1,2,3,1,0,1};
int shapes[8][7][2]; int nsh=0;
int (*plac)[7]; int np=0;
int *cellPlac[NC]; int cellCnt[NC];
unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
char occ[NC];
int bestCnt=-1; int bestSol[400][7]; int bestN=0;
int curSol[400][7]; int curN=0;
void savebest(const char*path){
  FILE*f=fopen(path,"w"); if(!f) return;
  for(int i=0;i<bestN;i++){for(int j=0;j<7;j++)fprintf(f,"%d %d%c",bestSol[i][j]%N,bestSol[i][j]/N,j==6?'\n':' ');}
  fclose(f);
}
void normshape(int s[7][2],int out[7][2]){
  int mx=100,my=100;
  for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}
  for(int i=0;i<7;i++){out[i][0]=s[i][0]-mx;out[i][1]=s[i][1]-my;}
}
int isdup(int out[7][2]){
  int a[7],b[7];
  for(int i=0;i<7;i++){a[i]=out[i][0]*10+out[i][1];}
  for(int s=0;s<nsh;s++){
    for(int i=0;i<7;i++){b[i]=shapes[s][i][0]*10+shapes[s][i][1];}
    // compare as multisets
    int ua[7],ub[7]; memcpy(ua,a,sizeof a); memcpy(ub,b,sizeof b);
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){if(ua[j]<ua[i]){int t=ua[i];ua[i]=ua[j];ua[j]=t;} if(ub[j]<ub[i]){int t=ub[i];ub[i]=ub[j];ub[j]=t;}}
    int eq=1; for(int i=0;i<7;i++) if(ua[i]!=ub[i]) eq=0;
    if(eq) return 1;
  }
  return 0;
}
void genshapes(){
  int cur[7][2];
  for(int i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
  for(int r=0;r<4;r++){
    int t[7][2]; for(int i=0;i<7;i++){t[i][0]=cur[i][1];t[i][1]=-cur[i][0];}
    memcpy(cur,t,sizeof t);
    int o[7][2]; normshape(cur,o); if(!isdup(o)){memcpy(shapes[nsh],o,sizeof o);nsh++;}
    int m[7][2]; for(int i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];}
    normshape(m,o); if(!isdup(o)){memcpy(shapes[nsh],o,sizeof o);nsh++;}
  }
}
int cellP[NC][300]; 
void genplac(){
  plac=malloc(sizeof(int)*7*30000);
  for(int s=0;s<nsh;s++){
    int w=0,h=0; for(int i=0;i<7;i++){if(shapes[s][i][0]>w)w=shapes[s][i][0];if(shapes[s][i][1]>h)h=shapes[s][i][1];}
    for(int ty=0;ty+h<N;ty++)for(int tx=0;tx+w<N;tx++){
      int *pp=plac[np];
      for(int i=0;i<7;i++){int x=tx+shapes[s][i][0],y=ty+shapes[s][i][1];pp[i]=y*N+x;}
      for(int i=0;i<7;i++) cellP[pp[i]][cellCnt[pp[i]]++]=np;
      np++;
    }
  }
}
void greedyFill(){
  memset(occ,0,sizeof occ); curN=0;
  for(int c=0;c<NC;c++){
    if(occ[c]) continue;
    int cnt=cellCnt[c], start=rnd(cnt>0?cnt:1), got=-1;
    for(int k=0;k<cnt;k++){
      int pi=cellP[c][(start+k)%cnt]; int *pp=plac[pi]; int ok=1;
      for(int j=0;j<7;j++) if(occ[pp[j]]){ok=0;break;}
      if(ok){got=pi;break;}
    }
    if(got>=0){int*pp=plac[got];for(int j=0;j<7;j++){occ[pp[j]]=1;curSol[curN][j]=pp[j];}curN++;}
  }
  if(curN>bestN){bestN=curN;memcpy(bestSol,curSol,sizeof(int)*7*curN);}
}
int main(int argc,char**argv){
  genshapes(); genplac();
  fprintf(stderr,"nsh=%d np=%d\n",nsh,np);
  rngs^=(unsigned long long)atoi(argv[1])*2654435761ULL+12345;
  int iters=atoi(argv[2]); double tl=atof(argv[3]);
  clock_t t0=clock();
  for(int i=0;i<iters;i++){
    greedyFill();
    if(((double)(clock()-t0))/CLOCKS_PER_SEC>tl) break;
  }
  printf("best %d\n",bestN);
  savebest(argv[4]);
  return 0;
}
