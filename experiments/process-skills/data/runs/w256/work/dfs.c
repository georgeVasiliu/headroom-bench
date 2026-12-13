#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define W 47
#define H 47
#define NC (W*H)
#define MAXP 17000
static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};
int NPL=0;
static int PL[MAXP][7];
static int cstart[NC+1]; static int clist[MAXP*7];
static int occ[NC], cnt[NC], blocked[MAXP];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
static int curset[400], curn=0;
static int bestn=0, bestset[400];
static int holes_left, pieces;
static long long nodes, nodelimit;
static int found_flag=0;
static clock_t t0; static double tlimit;
static inline void blockcell(int c){
  occ[c]=1;
  for(int t=cstart[c];t<cstart[c+1];t++){int p=clist[t]; if(blocked[p]++==0){for(int k=0;k<7;k++){int d=PL[p][k]; if(!occ[d]) cnt[d]--;}}}
}
static inline void unblockcell(int c){
  occ[c]=0;
  for(int t=cstart[c];t<cstart[c+1];t++){int p=clist[t]; if(--blocked[p]==0){for(int k=0;k<7;k++){int d=PL[p][k]; if(!occ[d]) cnt[d]++;}}}
}
static void save(const char* fn,int n,int*set){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<n;i++){for(int k=0;k<7;k++){int c=PL[set[i]][k]; fprintf(f,"%d %d ",c%W,c/W);} fprintf(f,"\n");}
  fclose(f);
}
static int freecells;
static int dfs(int hl){
  if(++nodes>nodelimit) return 0;
  if((nodes&0xFFFF)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit){nodelimit=0;return 0;} }
  // upper bound
  if(pieces + (freecells-hl)/7 <= bestn) return 0;
  int c=-1;
  for(int i=0;i<NC;i++) if(!occ[i]){c=i;break;}
  if(c<0){ found_flag=1; return 1; }
  int cand[64]; int nc=0;
  int bestscore[64];
  for(int t=cstart[c];t<cstart[c+1];t++){int p=clist[t]; if(blocked[p]) continue;
    if(nc<64){cand[nc]=p; bestscore[nc]=0; nc++;}}
  // heuristic: score = number of placement cells with cnt==1 (tighter is better -> smaller)
  for(int i=0;i<nc;i++){int p=cand[i]; int s=0; for(int k=0;k<7;k++){int d=PL[p][k]; if(d!=c && cnt[d]==1) s++;} bestscore[i]=s;}
  // shuffle then sort by score (simple insertion sort with random tiebreak)
  for(int i=nc-1;i>0;i--){int j=rndi(i+1); int t=cand[i];cand[i]=cand[j];cand[j]=t; t=bestscore[i];bestscore[i]=bestscore[j];bestscore[j]=t;}
  for(int i=1;i<nc;i++){int v=cand[i],sv=bestscore[i],j=i-1; while(j>=0&&bestscore[j]>sv){cand[j+1]=cand[j];bestscore[j+1]=bestscore[j];j--;} cand[j+1]=v;bestscore[j+1]=sv;}
  for(int i=0;i<nc;i++){
    int p=cand[i];
    for(int k=0;k<7;k++) blockcell(PL[p][k]);
    freecells-=7; pieces++; curset[curn++]=p;
    if(pieces>bestn){bestn=pieces; memcpy(bestset,curset,sizeof(int)*curn); save("/work/dfs_best.txt",bestn,bestset); fprintf(stderr,"  best=%d (hl=%d nodes=%lld)\n",bestn,hl,nodes);}
    if(dfs(hl)) return 1;
    curn--; pieces--; freecells+=7;
    for(int k=0;k<7;k++) unblockcell(PL[p][k]);
    if(nodes>nodelimit) return 0;
  }
  if(hl>0){
    blockcell(c); freecells--; 
    if(dfs(hl-1)) return 1;
    freecells++; unblockcell(c);
  }
  return 0;
}
int main(int argc,char**argv){
  rs^=(unsigned long long)(argc>1?atoi(argv[1]):1)*0x9E3779B97F4A7C15ULL;
  tlimit=argc>2?atof(argv[2]):30.0;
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
  int tc[NC]; memset(tc,0,sizeof tc);
  for(int p=0;p<NPL;p++) for(int i=0;i<7;i++) tc[PL[p][i]]++;
  cstart[0]=0; for(int i=0;i<NC;i++) cstart[i+1]=cstart[i]+tc[i];
  memset(tc,0,sizeof tc);
  for(int p=0;p<NPL;p++) for(int i=0;i<7;i++){int c=PL[p][i]; clist[cstart[c]+tc[c]++]=p;}
  fprintf(stderr,"NPL=%d\n",NPL);
  // initial best from file? start 0
  t0=clock();
  int target=284; // start from holes allowed = 284 (best known 275)
  while(1){
    memset(occ,0,sizeof occ); memset(blocked,0,sizeof(int)*NPL);
    for(int i=0;i<NC;i++) cnt[i]=cstart[i+1]-cstart[i];
    curn=0; pieces=0; freecells=NC; found_flag=0; nodes=0;
    nodelimit= (long long)3e6;
    dfs(target);
    fprintf(stderr,"target hl=%d -> bestn=%d nodes=%lld\n",target,bestn,nodes);
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
    int newtarget=NC-7*bestn-7; if(newtarget<0) newtarget=0;
    if(newtarget>=target) newtarget=target-7;
    if(newtarget<0) break;
    target=newtarget;
    if(found_flag) { if(target==0) break; }
  }
  save("/work/dfs_best.txt",bestn,bestset);
  fprintf(stderr,"FINAL bestn=%d\n",bestn);
  return 0;
}
