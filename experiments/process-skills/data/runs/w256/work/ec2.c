#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define W 47
#define H 47
#define NC (W*H)
#define MAXP 20000
static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};
int NPL=0;
static int PL[MAXP][7];
static int cellstart[NC+1]; static int *celllist;
static int occ[NC], cnt[NC], blocked[MAXP];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
static int bestholes=10000; static int bestset[400], bestn=0;
static int curset[400], curn=0;
static int holes=0;
static inline void blockcell(int c){
  occ[c]=1;
  for(int t=cellstart[c];t<cellstart[c+1];t++){int p=celllist[t]; if(blocked[p]++==0){for(int k=0;k<7;k++){int d=PL[p][k]; if(!occ[d]) cnt[d]--;}}}
}
static void unblockcell(int c){ /* not used in greedy */
  occ[c]=0;
}
static void place(int p){ for(int k=0;k<7;k++) blockcell(PL[p][k]); }
int main(int argc,char**argv){
  int seed=argc>1?atoi(argv[1]):1; rs^=(unsigned long long)seed*0x9E3779B97F4A7C15ULL;
  double tlimit=argc>2?atof(argv[2]):30.0;
  int shapes[8][7][2]; int ns=0;
  int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
  for(int r=0;r<4;r++){
    int tmp[7][2]; for(int i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
    memcpy(cur,tmp,sizeof tmp);
    for(int m=0;m<2;m++){
      int c2[7][2]; for(int i=0;i<7;i++){c2[i][0]= m? -cur[i][0]:cur[i][0]; c2[i][1]=cur[i][1];}
      int mnx=100,mny=100; for(int i=0;i<7;i++){if(c2[i][0]<mnx)mnx=c2[i][0];if(c2[i][1]<mny)mny=c2[i][1];}
      int dup=0;
      for(int k=0;k<ns;k++){int ok=1;for(int i=0;i<7;i++){int f=0;for(int j=0;j<7;j++) if(shapes[k][j][0]==c2[i][0]-mnx&&shapes[k][j][1]==c2[i][1]-mny){f=1;break;} if(!f){ok=0;break;}} if(ok){dup=1;break;}}
      if(!dup){ for(int i=0;i<7;i++){shapes[ns][i][0]=c2[i][0]-mnx;shapes[ns][i][1]=c2[i][1]-mny;} ns++; }
    }
  }
  for(int s=0;s<ns;s++){
    int bw=0,bh=0; for(int i=0;i<7;i++){if(shapes[s][i][0]>bw)bw=shapes[s][i][0];if(shapes[s][i][1]>bh)bh=shapes[s][i][1];}
    for(int oy=0;oy+bh<H;oy++) for(int ox=0;ox+bw<W;ox++){
      for(int i=0;i<7;i++) PL[NPL][i]=(shapes[s][i][1]+oy)*W+shapes[s][i][0]+ox;
      NPL++;
    }
  }
  int tot=0; int tc[NC]; memset(tc,0,sizeof tc);
  for(int p=0;p<NPL;p++) for(int i=0;i<7;i++) tc[PL[p][i]]++;
  celllist=malloc(sizeof(int)*NPL*7); cellstart[0]=0;
  for(int i=0;i<NC;i++) cellstart[i+1]=cellstart[i]+tc[i];
  memset(tc,0,sizeof tc);
  for(int p=0;p<NPL;p++) for(int i=0;i<7;i++){int c=PL[p][i]; celllist[cellstart[c]+tc[c]++]=p;}
  fprintf(stderr,"orient=%d placements=%d\n",ns,NPL);
  clock_t t0=clock();
  long long restarts=0;
  while(1){
    if((restarts&63)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
    restarts++;
    memset(occ,0,sizeof occ); memset(blocked,0,sizeof(int)*NPL);
    for(int i=0;i<NC;i++) cnt[i]=cellstart[i+1]-cellstart[i];
    holes=0; curn=0;
    while(1){
      int bestc=-1,bestv=1000;
      for(int c=0;c<NC;c++) if(!occ[c]&&cnt[c]<bestv){bestv=cnt[c];bestc=c;if(bestv==0)break;}
      if(bestc<0) break;
      if(bestv==0){ blockcell(bestc); holes++; if(holes>=bestholes) break; continue; }
      // gather feasible
      int cand[64]; int ncan=0;
      for(int t=cellstart[bestc];t<cellstart[bestc+1];t++){int p=celllist[t]; if(blocked[p]==0) cand[ncan++]=p;}
      if(ncan>64) ncan=64;
      int bsc=-1,bp=cand[0];
      for(int ci=0;ci<ncan;ci++){int pp=cand[ci]; int sc=0; for(int k=0;k<7;k++){int d=PL[pp][k]; if(cnt[d]==1) sc+=4; else if(cnt[d]==2) sc+=1;} if(sc>bsc||(sc==bsc&&rndi(2))){bsc=sc;bp=pp;}}
      int p=bp;
      place(p); curset[curn++]=p;
    }
    if(holes<bestholes){
      bestholes=holes; bestn=curn; memcpy(bestset,curset,sizeof(int)*curn);
      fprintf(stderr,"restart %lld holes=%d pieces=%d\n",restarts,holes,curn);
      FILE*f=fopen("/work/ec_best.txt","w");
      for(int i=0;i<curn;i++){for(int k=0;k<7;k++){int c=PL[curset[i]][k]; fprintf(f,"%d %d ",c%W,c/W);} fprintf(f,"\n");}
      fclose(f);
    }
  }
  fprintf(stderr,"done restarts=%lld best holes=%d pieces=%d\n",restarts,bestholes,bestn);
  return 0;
}
