#include "ls.h"

static unsigned long long rngstate=88172645463325252ULL;
static unsigned long long xr(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static int rnd(int m){ return (int)(xr()%(unsigned)m); }
static double rndd(void){ return (double)(xr()>>11)/9007199254740992.0; }

void readL(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f){fprintf(stderr,"no file\n");exit(1);}
  for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1){fprintf(stderr,"bad\n");exit(1);}
  fclose(f);
}
void writeL(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++){ for(int j=0;j<N;j++){ fprintf(f,"%d%c",L[i][j], j==N-1?'\n':' ');} }
  fclose(f);
}
int main(int argc,char**argv){
  N=atoi(argv[1]);
  rngstate=atoll(argv[2]);
  long long iters=atoll(argv[3]);
  const char*out=argv[4];
  const char*in=argc>5?argv[5]:0;
  if(in) readL(in); else { // dihedral-like default: use cyclic
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) L[i][j]=(i+j)%N;
  }
  rebuild();
  long long best=total; int bestL[24][24]; memcpy(bestL,L,sizeof(L));
  double T=0.8, Tmin=0.05;
  long long acc=0;
  for(long long it=0; it<iters; it++){
    double frac=(double)it/(double)iters;
    T=Tmin+(0.8-Tmin)*exp(-6.0*frac);
    int useCol = (rnd(2)==0);
    int i,j;
    if(!useCol){
      i=rnd(N); do{ j=rnd(N);}while(j==i);
      // find cycles of pi
      int pi[24],vis[24]; for(int c=0;c<N;c++){pi[c]=inv[j][L[i][c]];vis[c]=0;}
      // pick random start c, walk cycle
      int start=rnd(N), cyc[24],k=0,cur=start;
      do{ cyc[k++]=cur; cur=pi[cur]; }while(cur!=start && k<N);
      if(k<2) continue;
      // rotate: swap rows i,j entries on cycle columns
      for(int t=0;t<k;t++){int c=cyc[t]; int tmp=L[i][c]; L[i][c]=L[j][c]; L[j][c]=tmp;}
      for(int t=0;t<k;t++){int c=cyc[t]; inv[i][L[i][c]]=c; inv[j][L[j][c]]=c;}
      recalc(i); recalc(j);
      long long nt=totalFrom();
      double d=(double)(nt-total);
      if(d>=0 || rndd()<exp(d/T)){ total=nt; if(total>best){best=total; memcpy(bestL,L,sizeof(L)); writeL(out);} }
      else { for(int t=0;t<k;t++){int c=cyc[t]; int tmp=L[i][c]; L[i][c]=L[j][c]; L[j][c]=tmp;} for(int t=0;t<k;t++){int c=cyc[t]; inv[i][L[i][c]]=c; inv[j][L[j][c]]=c;} recalc(i); recalc(j); }
    } else {
      // column move: swap columns c1,c2 entries along cycle of rows
      int c1=rnd(N),c2; do{c2=rnd(N);}while(c2==c1);
      // sigma on rows: r -> row where symbol L[r][c1] appears in column c2
      int colinv[24][24]; // colinv[c][s]=row
      // build for c2 only
      int pos[24]; for(int r=0;r<N;r++) pos[L[r][c2]]=r;
      int pi[24]; for(int r=0;r<N;r++) pi[r]=pos[L[r][c1]];
      int start=rnd(N), cyc[24],k=0,cur=start;
      do{ cyc[k++]=cur; cur=pi[cur]; }while(cur!=start && k<N);
      if(k<2) continue;
      for(int t=0;t<k;t++){int r=cyc[t]; int tmp=L[r][c1]; L[r][c1]=L[r][c2]; L[r][c2]=tmp;}
      for(int t=0;t<k;t++){int r=cyc[t]; inv[r][L[r][c1]]=c1; inv[r][L[r][c2]]=c2;}
      // recalc all pairs involving rows in cycle: could be many; recalc all if k large
      for(int t=0;t<k;t++) recalc(cyc[t]);
      long long nt=totalFrom();
      double d=(double)(nt-total);
      if(d>=0 || rndd()<exp(d/T)){ total=nt; if(total>best){best=total; memcpy(bestL,L,sizeof(L)); writeL(out);} }
      else { for(int t=0;t<k;t++){int r=cyc[t]; int tmp=L[r][c1]; L[r][c1]=L[r][c2]; L[r][c2]=tmp;} for(int t=0;t<k;t++){int r=cyc[t]; inv[r][L[r][c1]]=c1; inv[r][L[r][c2]]=c2;} for(int t=0;t<k;t++) recalc(cyc[t]); }
    }
    acc++;
  }
  writeL(out);
  printf("n=%d best=%lld iters=%lld\n",N,best,iters);
  return 0;
}
