#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

static int N;
static int L[40][40];
static int posr[40][40];   /* posr[r][sym] = column of sym in row r */
static int colrow[40][40]; /* colrow[c][sym] = row of sym in col c */
static int cnt[40][40];
static long long score;
static unsigned long long rs;

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int m){ return (int)(xr()%(unsigned)m); }
static inline double drand(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

static int pc(int r,int s){
  int t=0;
  for(int c=0;c<N;c++){ int c2=posr[s][L[r][c]]; if(c2>c && L[r][c2]==L[s][c]) t++; }
  return t;
}

static void rebuild(void){
  for(int r=0;r<N;r++) for(int c=0;c<N;c++){ posr[r][L[r][c]]=c; colrow[c][L[r][c]]=r; }
  score=0;
  for(int r=0;r<N;r++) for(int s=0;s<N;s++) cnt[r][s]=0;
  for(int r=0;r<N;r++) for(int s=r+1;s<N;s++){ int v=pc(r,s); cnt[r][s]=cnt[s][r]=v; score+=v; }
}

static int loadfile(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return 0;
  for(int i=0;i<N;i++) for(int j=0;j<N;j++){ if(fscanf(f,"%d",&L[i][j])!=1){fclose(f);return 0;} }
  fclose(f); return 1;
}
static void savefile(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++){ for(int j=0;j<N;j++){ if(j) fputc(' ',f); fprintf(f,"%d",L[i][j]); } fputc('\n',f);} 
  fclose(f);
}
static int islatin(void){
  for(int r=0;r<N;r++){ int seen[40]; for(int z=0;z<40;z++) seen[z]=0; for(int c=0;c<N;c++){ int v=L[r][c]; if(v<0||v>=N||seen[v]) return 0; seen[v]=1; } }
  for(int c=0;c<N;c++){ int seen[40]; for(int z=0;z<40;z++) seen[z]=0; for(int r=0;r<N;r++){ int v=L[r][c]; if(v<0||v>=N||seen[v]) return 0; seen[v]=1; } }
  return 1;
}

/* find kempe cycle on rows for symbols x,y starting at r0; returns length, fills cyc */
static int kcycle(int x,int y,int r0,int*cyc){
  int k=0,cur=r0;
  do{ cyc[k++]=cur; int cx=posr[cur][x]; int ry=colrow[cx][y]; cur=ry; }while(cur!=r0 && k<N);
  return k;
}
/* apply (or undo, it is an involution) the switch of x,y on rows cyc[0..k-1] */
static void kswitch(int x,int y,int*cyc,int k){
  for(int i=0;i<k;i++){ int r=cyc[i]; int c1=posr[r][x], c2=posr[r][y]; L[r][c1]=y; L[r][c2]=x; posr[r][x]=c2; posr[r][y]=c1; }
  for(int i=0;i<k;i++){ int r=cyc[i]; colrow[posr[r][x]][x]=r; colrow[posr[r][y]][y]=r; }
}

int main(int argc,char**argv){
  if(argc<6){ fprintf(stderr,"usage: N seed seconds init out [cycle T0 T1 pk]\n"); return 1; }
  N=atoi(argv[1]);
  rs=strtoull(argv[2],0,10)*2654435761ULL+12345ULL; if(rs==0) rs=88172645463325252ULL;
  double total=atof(argv[3]);
  const char*init=argv[4];
  const char*out=argv[5];
  double cycle=(argc>6)?atof(argv[6]):1.0;
  double T0=(argc>7)?atof(argv[7]):3.0;
  double T1=(argc>8)?atof(argv[8]):0.02;
  int pk=(argc>9)?atoi(argv[9]):4;
  for(int i=0;i<3;i++) xr();
  if(init[0]=='R'){ for(int i=0;i<N;i++)for(int j=0;j<N;j++) L[i][j]=(i+j)%N; }
  else if(strcmp(init,"-")!=0){ if(!loadfile(init)){fprintf(stderr,"load fail\n");return 1;} }
  else { for(int i=0;i<N;i++)for(int j=0;j<N;j++) L[i][j]=(i+j)%N; }
  rebuild();
  if(init[0]=='R'){
    int kk=atoi(init+1);
    for(int t=0;t<kk;t++){
      int x=ri(N),y=ri(N); if(x==y) continue;
      int cyc[40]; int k=kcycle(x,y,ri(N),cyc); if(k>=N) continue;
      kswitch(x,y,cyc,k);
    }
    rebuild();
  }
  if(!islatin()){ fprintf(stderr,"init not latin\n"); return 1; }
  long long best=score; static int bestL[40][40]; memcpy(bestL,L,sizeof(L));
  savefile(out);
  fprintf(stderr,"start score %lld\n",score);
  clock_t t0=clock();
  double elapsed=0.0;
  long long iter=0;
  int cyc_no=0;
  int mark[40], cyc[40], nv[40];
  while(elapsed<total){
    memcpy(L,bestL,sizeof(L));
    rebuild();
    if(cyc_no>0){
      int kk=1+ri(pk);
      for(int t=0;t<kk;t++){
        int x=ri(N),y=ri(N); if(x==y) continue;
        int k=kcycle(x,y,ri(N),cyc); if(k>=N) continue;
        kswitch(x,y,cyc,k);
      }
      rebuild();
    }
    clock_t c0=clock();
    double e=0.0;
    while(1){
      if((iter&255)==0){
        e=(double)(clock()-c0)/CLOCKS_PER_SEC;
        if(e>cycle) break;
      }
      iter++;
      double T=T0*pow(T1/T0,e/cycle);
      int x=ri(N), y=ri(N); if(x==y) continue;
      int k=kcycle(x,y,ri(N),cyc); if(k>=N) continue;
      for(int i2=0;i2<N;i2++) mark[i2]=0;
      for(int i2=0;i2<k;i2++) mark[cyc[i2]]=1;
      long long old=0;
      for(int i2=0;i2<k;i2++){ int r=cyc[i2];
        for(int s=0;s<N;s++) if(s!=r && (!mark[s] || s>r)) old+=cnt[r][s];
      }
      kswitch(x,y,cyc,k);
      long long nw=0;
      for(int i2=0;i2<k;i2++){ int r=cyc[i2];
        for(int s=0;s<N;s++) if(s!=r && (!mark[s] || s>r)){ int v=pc(r,s); nv[s]=v; nw+=v; }
      }
      long long delta=nw-old;
      int acc=0;
      if(delta>=0) acc=1;
      else if(drand()<exp((double)delta/T)) acc=1;
      if(acc){
        for(int i2=0;i2<k;i2++){ int r=cyc[i2];
          for(int s=0;s<N;s++) if(s!=r && (!mark[s] || s>r)){ int v=pc(r,s); cnt[r][s]=cnt[s][r]=v; }
        }
        score+=delta;
        if(score>best){ best=score; memcpy(bestL,L,sizeof(L)); savefile(out); }
      } else {
        kswitch(x,y,cyc,k);
      }
    }
    cyc_no++;
    elapsed=(double)(clock()-t0)/CLOCKS_PER_SEC;
    fprintf(stderr,"cycle %d best %lld iter %lld elapsed %.1f\n",cyc_no,best,iter,elapsed);
  }
  memcpy(L,bestL,sizeof(L));
  savefile(out);
  if(!islatin()){ fprintf(stderr,"FINAL NOT LATIN\n"); return 1; }
  printf("BEST %lld\n",best);
  return 0;
}
