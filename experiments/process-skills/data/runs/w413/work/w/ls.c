#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC 2209
typedef unsigned long long u64;
int pcnt=0; int pcell[40000][7]; int nshapes=0; int shapes[8][7][2];
int *cellp[NC]; int cellpc[NC];
u64 occ[47];
int plist[4000]; int npieces=0;
int cellpiece[NC];
double tstart;
double nowt(){return (double)clock()/CLOCKS_PER_SEC;}
int rs=987654321;
static inline int rnd(){rs^=rs<<13;rs^=rs>>17;rs^=rs<<5;return rs&0x7fffffff;}
static inline int canplace(int p){for(int i=0;i<7;i++){int c=pcell[p][i];if(occ[c/N]>>(c%N)&1)return 0;}return 1;}
static inline void doplace(int p){for(int i=0;i<7;i++){int c=pcell[p][i];occ[c/N]|=1ULL<<(c%N);}}
static inline void undoplace(int p){for(int i=0;i<7;i++){int c=pcell[p][i];occ[c/N]&=~(1ULL<<(c%N));}}
void addpiece(int p){int idx=npieces++;plist[idx]=p;for(int i=0;i<7;i++)cellpiece[pcell[p][i]]=idx;doplace(p);}
void delpiece(int idx){int p=plist[idx];for(int i=0;i<7;i++){int c=pcell[p][i];occ[c/N]&=~(1ULL<<(c%N));cellpiece[c]=-1;}npieces--;if(idx!=npieces){int q=plist[npieces];plist[idx]=q;for(int i=0;i<7;i++)cellpiece[pcell[q][i]]=idx;}}
int cmpint(const void*a,const void*b){return (*(int*)a)-(*(int*)b);}
void initshapes(){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
  int cand[16][7][2]; int nc=0;
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){cand[nc][i][0]=cur[i][0];cand[nc][i][1]=cur[i][1];} nc++;
    for(int i=0;i<7;i++){cand[nc][i][0]=-cur[i][0];cand[nc][i][1]=cur[i][1];} nc++;
    int nx[7][2]; for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}
    for(int i=0;i<7;i++){cur[i][0]=nx[i][0];cur[i][1]=nx[i][1];}
  }
  for(int c=0;c<nc;c++){
    int mnx=99,mny=99; for(int i=0;i<7;i++){if(cand[c][i][0]<mnx)mnx=cand[c][i][0];if(cand[c][i][1]<mny)mny=cand[c][i][1];}
    int a[7]; for(int i=0;i<7;i++)a[i]=(cand[c][i][0]-mnx)*100+(cand[c][i][1]-mny);
    int dup=0;
    for(int s=0;s<nshapes&&!dup;s++){int b[7];for(int i=0;i<7;i++)b[i]=shapes[s][i][0]*100+shapes[s][i][1];qsort(b,7,sizeof(int),cmpint);int aa[7];memcpy(aa,a,sizeof(a));qsort(aa,7,sizeof(int),cmpint);int eq=1;for(int i=0;i<7;i++)if(aa[i]!=b[i])eq=0;if(eq)dup=1;}
    if(dup)continue;
    for(int i=0;i<7;i++){shapes[nshapes][i][0]=cand[c][i][0]-mnx;shapes[nshapes][i][1]=cand[c][i][1]-mny;}
    nshapes++;
  }
  for(int s=0;s<nshapes;s++){
    int w=0,h=0; for(int i=0;i<7;i++){if(shapes[s][i][0]>w)w=shapes[s][i][0];if(shapes[s][i][1]>h)h=shapes[s][i][1];}
    for(int dy=0;dy+h<N;dy++)for(int dx=0;dx+w<N;dx++){
      for(int i=0;i<7;i++) pcell[pcnt][i]=(dy+shapes[s][i][1])*N+(dx+shapes[s][i][0]);
      pcnt++;
    }
  }
  for(int i=0;i<NC;i++){cellp[i]=malloc(sizeof(int)*64);cellpc[i]=0;}
  for(int p=0;p<pcnt;p++)for(int i=0;i<7;i++){int c=pcell[p][i];cellp[c][cellpc[c]++]=p;}
}
void reset(){memset(occ,0,sizeof(occ));npieces=0;for(int i=0;i<NC;i++)cellpiece[i]=-1;}
int greedy(int noise){
  reset();
  int buf[200];
  for(int pos=0;pos<NC;pos++){
    if(occ[pos/N]>>(pos%N)&1) continue;
    int nb=0;
    for(int i=0;i<cellpc[pos];i++){int p=cellp[pos][i];if(canplace(p))buf[nb++]=p;}
    if(!nb) continue;
    int pick;
    if(noise<=0) pick=buf[0];
    else { // choose best of a few random candidates by lookahead: prefer placement whose lowest extra cells...
      int k=1+(rnd()%noise); if(k>nb)k=nb; pick=buf[rnd()%nb];
      // simple heuristic: maximize number of cells filled in the same row band (compactness)
      long bestscore=-1;
      for(int t=0;t<k;t++){int p=buf[rnd()%nb]; long s=0;
        for(int i=0;i<7;i++){int c=pcell[p][i];int x=c%N,y=c/N;s+= (y*100+x);} // prefer low y then low x
        if(s>bestscore){bestscore=s;pick=p;}
      }
    }
    addpiece(pick);
  }
  return npieces;
}
// region solve
int boxx0,boxx1,boxy0,boxy1;
int rcells[600]; int rn=0; int rpos[NC]; // index in rcells or -1
u64 rfree_mask; // bitmask over rcells
int rbest; int rsol[100]; int rbestn; int rcur[100]; int rcurcnt;
long long rnodes, rlimit;
void rdfs(u64 covered,int cnt){
  rnodes++;
  if(rnodes>rlimit) return;
  int rem=rn-__builtin_popcountll(covered);
  if(cnt+rem/7<=rbest) return;
  int j=0; while(j<rn && (covered>>j&1)) j++;
  if(j>=rn){ if(cnt>rbest){rbest=cnt;rbestn=rcurcnt;memcpy(rsol,rcur,sizeof(int)*rcurcnt);} return;}
  // placements covering cell rcells[j] fully inside rfree_mask and not covered
  int c=rcells[j];
  int n=cellpc[c];
  for(int i=0;i<n;i++){
    int p=cellp[c][i];
    u64 m=0; int ok=1;
    for(int t=0;t<7;t++){int cc=pcell[p][t]; int ri=rpos[cc]; if(ri<0){ok=0;break;} m|=1ULL<<ri;}
    if(!ok) continue;
    if(m & covered) continue;
    rcur[rcurcnt++]=p;
    rdfs(covered|m,cnt+1);
    rcurcnt--;
    if(rnodes>rlimit) return;
  }
  // skip
  rdfs(covered|(1ULL<<j),cnt);
}
int holes[NC];
int removed[500]; int nremoved;
int repair(int R,double tlimit,int nodelimit){
  int improvedany=0;
  for(int rounds=0;rounds<200;rounds++){
    int nh=0;
    for(int i=0;i<NC;i++) if(!(occ[i/N]>>(i%N)&1)) holes[nh++]=i;
    if(nh<=4) return 1;
    int improved=0;
    // shuffle holes
    for(int i=nh-1;i>0;i--){int j=rnd()%(i+1);int t=holes[i];holes[i]=holes[j];holes[j]=t;}
    for(int hi=0;hi<nh && nowt()-tstart<tlimit;hi++){
      int h=holes[hi];
      int hx=h%N, hy=h/N;
      int x0=hx-R; if(x0<0)x0=0; int x1=hx+R; if(x1>N-1)x1=N-1;
      int y0=hy-R; if(y0<0)y0=0; int y1=hy+R; if(y1>N-1)y1=N-1;
      if(!(occ[h/N]>>(h%N)&1)) {} else continue; // hole may be filled by now
      // remove pieces intersecting box
      nremoved=0;
      int cntbox=0;
      for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){
        int c=y*N+x;
        int pi=cellpiece[c];
        if(pi>=0){ int dup=0; for(int t=0;t<nremoved;t++) if(removed[t]==plist[pi]){dup=1;break;} if(!dup){removed[nremoved++]=plist[pi];} }
        if(!(occ[y]>>x&1)) cntbox++;
      }
      // need piece indices; store placement ids, find index by cellpiece of first cell
      // delete them
      for(int t=0;t<nremoved;t++){
        int p=removed[t];
        int idx=cellpiece[pcell[p][0]];
        if(idx>=0) delpiece(idx);
      }
      // build region
      rn=0;
      for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){
        int c=y*N+x; rpos[c]=-1;
        if(!(occ[y]>>x&1)){ rcells[rn]=c; rpos[c]=rn; rn++; }
      }
      rbest=0;rbestn=0;rcurcnt=0;rnodes=0;rlimit=nodelimit;
      rdfs(0ULL,0);
      int newcnt=rbest;
      if(newcnt>cntbox){
        // apply
        for(int t=0;t<rbestn;t++) addpiece(rsol[t]);
        improved=1; improvedany=1;
      } else {
        // revert
        for(int t=0;t<nremoved;t++) addpiece(removed[t]);
      }
    }
    if(!improved) break;
  }
  return improvedany;
}
int main(int argc,char**argv){
  double TL=argc>1?atof(argv[1]):30;
  int R=argc>2?atoi(argv[2]):6;
  tstart=nowt();
  initshapes();
  fprintf(stderr,"placements %d\n",pcnt);
  int best=0; int bestsol[4000]; int bestn=0;
  int iter=0;
  while(nowt()-tstart<TL){
    int g=greedy(4);
    iter++;
    if(g>best){best=g;memcpy(bestsol,plist,sizeof(int)*g);bestn=g;
      FILE*f=fopen("best.txt","w");fprintf(f,"%d\n",bestn);
      for(int i=0;i<bestn;i++){int p=bestsol[i];for(int j=0;j<7;j++)fprintf(f,"%d %d ",pcell[p][j]%N,pcell[p][j]/N);fprintf(f,"\n");}
      fclose(f);
      fprintf(stderr,"greedy best=%d t=%.1f\n",best,nowt()-tstart);}
    repair(R,TL,30000);
    if(npieces>best){
      best=npieces; bestn=npieces; memcpy(bestsol,plist,sizeof(int)*npieces);
      fprintf(stderr,"REPAIR best=%d t=%.1f\n",best,nowt()-tstart);
      // save
      FILE*f=fopen("best.txt","w");fprintf(f,"%d\n",bestn);
      for(int i=0;i<bestn;i++){int p=bestsol[i];for(int j=0;j<7;j++)fprintf(f,"%d %d ",pcell[p][j]%N,pcell[p][j]/N);fprintf(f,"\n");}
      fclose(f);
    }
  }
  fprintf(stderr,"iters=%d best=%d\n",iter,best);
  FILE*f=fopen("best.txt","w");fprintf(f,"%d\n",bestn);
  for(int i=0;i<bestn;i++){int p=bestsol[i];for(int j=0;j<7;j++)fprintf(f,"%d %d ",pcell[p][j]%N,pcell[p][j]/N);fprintf(f,"\n");}
  fclose(f);
  return 0;
}
