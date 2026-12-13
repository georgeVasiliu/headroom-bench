#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC 2209
#define MAXPL 20000
#define MAXCP 600
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static int shapes[8][7][2]={
 {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}},
 {{0,0},{0,1},{0,2},{0,3},{1,2},{2,2},{2,3}},
 {{0,0},{0,1},{1,1},{2,0},{2,1},{2,2},{2,3}},
 {{0,0},{0,2},{1,0},{1,1},{1,2},{2,0},{3,0}},
 {{0,0},{0,2},{1,0},{1,1},{1,2},{2,2},{3,2}},
 {{0,0},{1,0},{2,0},{2,1},{2,2},{3,0},{3,2}},
 {{0,2},{0,3},{1,2},{2,0},{2,1},{2,2},{2,3}},
 {{0,2},{1,2},{2,0},{2,1},{2,2},{3,0},{3,2}}
};
int pl[MAXPL][7]; int npl=0;
int cellPl[NC][MAXCP]; int cellCnt[NC];
int inReg[NC];
unsigned char occ[NC];
unsigned char alive[MAXPL];
int cnt[NC];
int stamp[MAXPL]; int curstamp=0;
int sol[400],nsol,bestSol[400],nbest=0;
int cellList[NC],ncell;
int maxholes=0; // unused in greedy
void genPl(int region){
  npl=0;
  for(int c=0;c<NC;c++){cellCnt[c]=0;}
  for(int s=0;s<8;s++){
    int mx=0,my=0;
    for(int k=0;k<7;k++){if(shapes[s][k][0]>mx)mx=shapes[s][k][0]; if(shapes[s][k][1]>my)my=shapes[s][k][1];}
    for(int dx=0;dx+mx<N;dx++)for(int dy=0;dy+my<N;dy++){
      int ok=1; int cells[7];
      for(int k=0;k<7;k++){int x=dx+shapes[s][k][0],y=dy+shapes[s][k][1]; cells[k]=y*N+x;}
      if(region){for(int k=0;k<7;k++) if(!inReg[cells[k]]){ok=0;break;}}
      if(!ok)continue;
      for(int k=0;k<7;k++) pl[npl][k]=cells[k];
      npl++;
    }
  }
  for(int p=0;p<npl;p++)for(int k=0;k<7;k++){int c=pl[p][k]; cellPl[c][cellCnt[c]++]=p;}
}
void place(int p){
  curstamp++;
  for(int k=0;k<7;k++) occ[pl[p][k]]=1;
  for(int k=0;k<7;k++){int c=pl[p][k];
    for(int j=0;j<cellCnt[c];j++){int q=cellPl[c][j];
      if(alive[q]&&stamp[q]!=curstamp){stamp[q]=curstamp;alive[q]=0;
        for(int t=0;t<7;t++)cnt[pl[q][t]]--;
      }
    }
  }
  sol[nsol++]=p;
}
int greedy(){
  memset(occ,0,NC);
  memset(alive,1,npl);
  for(int i=0;i<ncell;i++){int c=cellList[i];cnt[c]=cellCnt[c];}
  nsol=0;
  int cand[600];
  while(1){
    int best=-1,bc=1000000;
    for(int i=0;i<ncell;i++){int c=cellList[i]; if(!occ[c]&&cnt[c]>0&&cnt[c]<bc){bc=cnt[c];best=c; if(bc==1)break;}}
    if(best<0||bc==0)break;
    int m=0;
    for(int j=0;j<cellCnt[best];j++){int q=cellPl[best][j]; if(alive[q])cand[m++]=q;}
    if(m==0)break;
    int p=cand[rnd()%m];
    place(p);
  }
  return nsol;
}
int main(int argc,char**argv){
  // args: regionfile(or "-") seconds outfile
  const char*regf=argv[1]; double secs=atof(argv[2]); const char*outf=argv[3];
  int region=0;
  for(int c=0;c<NC;c++)inReg[c]=1;
  if(strcmp(regf,"-")!=0){
    FILE*f=fopen(regf,"r"); region=1;
    char line[200];
    for(int y=0;y<N;y++){ if(!fgets(line,sizeof line,f))break; int x=0; for(char*q=line;*q&&x<N;q++){ if(*q=='1')inReg[y*N+x]=1; else if(*q=='0')inReg[y*N+x]=0; x++; } }
    fclose(f);
  }
  ncell=0; for(int c=0;c<NC;c++) if(inReg[c]) cellList[ncell++]=c;
  genPl(region);
  fprintf(stderr,"placements %d cells %d\n",npl,ncell);
  clock_t t0=clock();
  long iters=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
    int v=greedy();
    iters++;
    if(v>nbest){nbest=v; memcpy(bestSol,sol,sizeof(int)*nsol);
      FILE*f=fopen(outf,"w");
      for(int i=0;i<nbest;i++){ for(int k=0;k<7;k++){fprintf(f,"%d %d ",pl[bestSol[i]][k]%N,pl[bestSol[i]][k]/N);} fprintf(f,"\n"); }
      fclose(f);
      fprintf(stderr,"iter %ld best %d t=%.1f\n",iters,nbest,(double)(clock()-t0)/CLOCKS_PER_SEC);
    }
  }
  fprintf(stderr,"done iters=%ld best=%d\n",iters,nbest);
  return 0;
}
