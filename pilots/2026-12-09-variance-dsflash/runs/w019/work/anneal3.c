#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

static int N;
static int L[40][40];
static int cnt[40][40];
static long long score;
static int pos_[40];
static unsigned long long rs;

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int m){ return (int)(xr()%(unsigned)m); }
static inline double drand(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

static int pc(int r,int s){
  int c;
  for(c=0;c<N;c++) pos_[L[s][c]]=c;
  int t=0;
  for(c=0;c<N;c++){
    int c2=pos_[L[r][c]];
    if(c2>c && L[r][c2]==L[s][c]) t++;
  }
  return t;
}

static void recount(void){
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

static void transpose_move(int r1,int r2,int c1,int c2){
  int t=L[r1][c1]; L[r1][c1]=L[r1][c2]; L[r1][c2]=t;
  t=L[r2][c1]; L[r2][c1]=L[r2][c2]; L[r2][c2]=t;
}

int main(int argc,char**argv){
  if(argc<6){ fprintf(stderr,"usage: N seed seconds init out\n"); return 1; }
  N=atoi(argv[1]);
  rs=strtoull(argv[2],0,10)*2654435761ULL+12345ULL; if(rs==0) rs=88172645463325252ULL;
  double total=atof(argv[3]);
  const char*init=argv[4];
  const char*out=argv[5];
  for(int i=0;i<3;i++) xr();
  if(init[0]=='R'){ for(int i=0;i<N;i++)for(int j=0;j<N;j++) L[i][j]=(i+j)%N;
    int kk=atoi(init+1); for(int t=0;t<kk;t++){int r1=ri(N),r2=ri(N),c1=ri(N),c2=ri(N); if(r1!=r2&&c1!=c2) transpose_move(r1,r2,c1,c2);} }
  else if(strcmp(init,"-")!=0){ if(!loadfile(init)){fprintf(stderr,"load fail\n");return 1;} }
  else { for(int i=0;i<N;i++)for(int j=0;j<N;j++) L[i][j]=(i+j)%N; }
  recount();
  long long best=score; static int bestL[40][40]; memcpy(bestL,L,sizeof(L));
  fprintf(stderr,"start score %lld\n",score);
  clock_t t0=clock();
  double cycle=(argc>6)?atof(argv[6]):1.0; int pk=(argc>7)?atoi(argv[7]):(N/2+2);
  double elapsed=0.0;
  long long iter=0;
  int cyc=0;
  while(elapsed<total){
    /* start cycle: from best, perturb */
    memcpy(L,bestL,sizeof(L));
    if(cyc>0){
      int k=3+ri(pk);
      for(int t=0;t<k;t++){
        int r1=ri(N),r2=ri(N),c1=ri(N),c2=ri(N);
        if(r1!=r2&&c1!=c2) transpose_move(r1,r2,c1,c2);
      }
    }
    recount();
    long long cur=score;
    if(cur>best){best=cur;memcpy(bestL,L,sizeof(L));}
    double T0=(argc>8)?atof(argv[8]):1.6; double T1=(argc>9)?atof(argv[9]):0.02;
    clock_t c0=clock();
    double e=0.0;
    while(1){
      if((iter&511)==0){
        e=(double)(clock()-c0)/CLOCKS_PER_SEC;
        if(e>cycle) break;
      }
      iter++;
      double T=T0*pow(T1/T0,e/cycle);
      int r1=ri(N), r2=ri(N); if(r1==r2) continue;
      int c1=ri(N), c2=ri(N); if(c1==c2) continue;
      long long old=0; int old1[40],old2[40];
      for(int s=0;s<N;s++) if(s!=r1){ old+=cnt[r1][s]; old1[s]=cnt[r1][s]; }
      for(int s=0;s<N;s++) if(s!=r2&&s!=r1){ old+=cnt[r2][s]; old2[s]=cnt[r2][s]; }
      transpose_move(r1,r2,c1,c2);
      long long nw=0; int new1[40],new2[40];
      for(int s=0;s<N;s++) if(s!=r1){ int v=pc(r1,s); new1[s]=v; nw+=v; }
      for(int s=0;s<N;s++) if(s!=r2&&s!=r1){ int v=pc(r2,s); new2[s]=v; nw+=v; }
      long long delta=nw-old;
      int acc=0;
      if(delta>=0) acc=1;
      else if(drand()<exp((double)delta/T)) acc=1;
      if(acc){
        score+=delta;
        if(iter<200000){ /* verify latinness */
          int bad=0;
          for(int cc=0;cc<N;cc++){ int seen[40]; for(int z=0;z<40;z++) seen[z]=0;
            for(int rr=0;rr<N;rr++){ int v=L[rr][cc]; if(v<0||v>=N||seen[v]) bad=1; else seen[v]=1; } }
          for(int rr=0;rr<N;rr++){ int seen[40]; for(int z=0;z<40;z++) seen[z]=0;
            for(int cc=0;cc<N;cc++){ int v=L[rr][cc]; if(v<0||v>=N||seen[v]) bad=1; else seen[v]=1; } }
          if(bad){ fprintf(stderr,"CORRUPT at iter %lld move r1=%d r2=%d c1=%d c2=%d delta=%lld\n",iter,r1,r2,c1,c2,delta);
            for(int rr=0;rr<N;rr++){ for(int cc=0;cc<N;cc++) fprintf(stderr,"%d ",L[rr][cc]); fprintf(stderr,"\n"); }
            return 2; }
        }
        for(int s=0;s<N;s++) if(s!=r1){ cnt[r1][s]=new1[s]; cnt[s][r1]=new1[s]; }
        for(int s=0;s<N;s++) if(s!=r2&&s!=r1){ cnt[r2][s]=new2[s]; cnt[s][r2]=new2[s]; }
        if(score>best){ best=score; memcpy(bestL,L,sizeof(L)); savefile(out); }
      } else {
        transpose_move(r1,r2,c1,c2);
      }
    }
    cyc++;
    elapsed=(double)(clock()-t0)/CLOCKS_PER_SEC;
    fprintf(stderr,"cycle %d best %lld iter %lld elapsed %.1f\n",cyc,best,iter,elapsed);
  }
  memcpy(L,bestL,sizeof(L));
  savefile(out);
  printf("BEST %lld\n",best);
  return 0;
}
