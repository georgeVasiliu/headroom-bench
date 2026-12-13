#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int N=20;
static int L[64][64];
static int bestL[64][64];
static int sig_[64];
static int colof[64];
static int cyc[64];
static int pairc[64][64];
static long total=0;
static long bestTotal=-1;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned long long)m); }

static inline int cpair(int r,int s){
  int *Lr=L[r],*Ls=L[s];
  for(int c=0;c<N;c++) sig_[Lr[c]]=Ls[c];
  int cnt=0;
  for(int a=0;a<N;a++) if(sig_[a]!=a && sig_[sig_[a]]==a) cnt++;
  return cnt>>1;
}
static void recompute_all(){
  total=0;
  for(int r=0;r<N;r++) for(int s=r+1;s<N;s++){ int c=cpair(r,s); pairc[r][s]=pairc[s][r]=c; total+=c; }
}

static void init_dihedral(){
  /* 0..N/2-1 rotations, N/2..N-1 reflections: elements r^a and s r^a */
  int m=N/2;
  for(int i=0;i<N;i++) for(int j=0;j<N;j++){
    int res;
    if(i<m && j<m) res=(i+j)%m;
    else if(i<m && j>=m) res=m+((j-m)-i%m+m*100)%m;
    else if(i>=m && j<m) res=m+((i-m)+j)%m;
    else res=((j-m)-(i-m)+m*100)%m;
    L[i][j]=res;
  }
}
static void init_cyclic(){ for(int i=0;i<N;i++) for(int j=0;j<N;j++) L[i][j]=(i+j)%N; }
static void init_random(){ init_cyclic(); for(int it=0; it<3000; it++){ int r=rnd(N), s=rnd(N); if(r==s) continue; int *Lr=L[r],*Ls=L[s]; for(int c=0;c<N;c++){ sig_[Lr[c]]=Ls[c]; colof[Lr[c]]=c;} int a0=rnd(N),a=a0,len=0; do{cyc[len++]=a;a=sig_[a];}while(a!=a0&&len<N); for(int i=0;i<len;i++){int c=colof[cyc[i]];int t=Lr[c];Lr[c]=Ls[c];Ls[c]=t;} } }

static void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++){ for(int j=0;j<N;j++){ if(j) fputc(' ',f); fprintf(f,"%d",L[i][j]); } fputc('\n',f);} 
  fclose(f);
}
static void savebest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++){ for(int j=0;j<N;j++){ if(j) fputc(' ',f); fprintf(f,"%d",bestL[i][j]); } fputc('\n',f);} 
  fclose(f);
}
static int load(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return 0;
  for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1){fclose(f);return 0;}
  fclose(f); return 1;
}

/* validate latin */
static int islatin(){
  for(int i=0;i<N;i++){ int seen[64]={0}; for(int j=0;j<N;j++){ if(L[i][j]<0||L[i][j]>=N||seen[L[i][j]]) return 0; seen[L[i][j]]=1;} }
  for(int j=0;j<N;j++){ int seen[64]={0}; for(int i=0;i<N;i++){ if(seen[L[i][j]]) return 0; seen[L[i][j]]=1;} }
  return 1;
}

int main(int argc,char**argv){
  if(argc<3){ fprintf(stderr,"usage: ls N mode iters seed [outfile] [infile]\n"); return 1; }
  N=atoi(argv[1]);
  const char*mode=argv[2];
  long iters=atol(argv[3]);
  rs= (unsigned long long)atoll(argv[4]) * 2654435761ULL + 1234567ULL;
  if(rs==0) rs=12345;
  const char*out = argc>5? argv[5] : "best.txt";
  if(!strcmp(mode,"dih")) init_dihedral();
  else if(!strcmp(mode,"cyc")) init_cyclic();
  else if(!strcmp(mode,"rand")) init_random();
  else if(!strcmp(mode,"file")) { if(argc>6){ if(!load(argv[6])){ fprintf(stderr,"load fail\n"); return 1;} } }
  else if(!strcmp(mode,"eval")) { if(argc>6) load(argv[6]); recompute_all(); printf("TOTAL %ld\n",total); return 0; }
  if(!islatin()){ fprintf(stderr,"not latin\n"); return 1; }
  recompute_all();
  bestTotal=total; memcpy(bestL,L,sizeof(L));
  fprintf(stderr,"start total=%ld\n",total);
  long t=0;
  double Tstart=1.2, Tend=0.02;
  double Temp=Tstart;
  long sinceImprove=0;
  while(t<iters){
    /* choose move */
    int r=rnd(N), s=rnd(N);
    if(r==s){ t++; continue; }
    if(r>s){ int tt=r;r=s;s=tt; }
    int *Lr=L[r],*Ls=L[s];
    for(int c=0;c<N;c++){ sig_[Lr[c]]=Ls[c]; colof[Lr[c]]=c; }
    int a0=rnd(N);
    int a=a0,len=0;
    do { cyc[len++]=a; a=sig_[a]; } while(a!=a0 && len<N);
    if(len<2){ t++; continue; }
    /* apply swap along cycle */
    for(int i=0;i<len;i++){ int c=colof[cyc[i]]; int tmp=Lr[c]; Lr[c]=Ls[c]; Ls[c]=tmp; }
    /* compute new pair counts for pairs involving r or s */
    long delta=0;
    for(int x=0;x<N;x++){
      if(x==r||x==s) continue;
      int rr=r< x? r:x, ss=r<x? x:r;
      int old=pairc[rr][ss];
      int nw=cpair(rr,ss);
      delta += nw-old;
      pairc[rr][ss]=pairc[ss][rr]=nw;
      rr=s<x? s:x; ss=s<x? x:s;
      old=pairc[rr][ss];
      nw=cpair(rr,ss);
      delta += nw-old;
      pairc[rr][ss]=pairc[ss][rr]=nw;
    }
    { int old=pairc[r][s]; int nw=cpair(r,s); delta+=nw-old; pairc[r][s]=pairc[s][r]=nw; }
    int accept=0;
    if(delta>=0) accept=1;
    else { double p=exp((double)delta/Temp); if((double)(xr()>>11)/9007199254740992.0 < p) accept=1; }
    if(accept){
      total+=delta;
      if(total>bestTotal){
        bestTotal=total; memcpy(bestL,L,sizeof(L)); savebest(out); sinceImprove=0;
        fprintf(stderr,"t=%ld best=%ld\n",t,bestTotal);
      } else sinceImprove++;
    } else {
      /* undo */
      for(int i=0;i<len;i++){ int c=colof[cyc[i]]; int tmp=Lr[c]; Lr[c]=Ls[c]; Ls[c]=tmp; }
      for(int x=0;x<N;x++){
        if(x==r||x==s) continue;
        int rr=r<x?r:x, ss=r<x?x:r; pairc[rr][ss]=pairc[ss][rr]=cpair(rr,ss);
        rr=s<x?s:x; ss=s<x?x:s; pairc[rr][ss]=pairc[ss][rr]=cpair(rr,ss);
      }
      pairc[r][s]=pairc[s][r]=cpair(r,s);
    }
    t++;
    /* cooling */
    Temp = Tstart*pow(Tend/Tstart,(double)t/(double)iters);
    if(Temp<0.02) Temp=0.02;
    /* occasional transpose */
    if((xr()&63)==0){ for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){int tt=L[i][j];L[i][j]=L[j][i];L[j][i]=tt;} recompute_all(); }
  }
  printf("BEST %ld\n",bestTotal);
  savebest(out);
  return 0;
}
