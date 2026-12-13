#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 24
static int n;
static int L[MAXN][MAXN], pos[MAXN][MAXN];
static int pc[MAXN][MAXN];
static long long total;
static int bestL[MAXN][MAXN];
static long long bestTotal=-1;

static unsigned long long rs;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>33); }

static int c2of(int r1,int r2){
  int cnt=0;
  for(int c=0;c<n;c++){
    int d=pos[r2][L[r1][c]];
    if(d>c && pos[r2][L[r1][d]]==c) cnt++;
  }
  return cnt;
}

static void recompute_all(void){
  total=0;
  for(int r=0;r<n;r++)for(int s=0;s<n;s++) pos[r][L[r][s]]=s;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){ int v=c2of(i,j); pc[i][j]=pc[j][i]=v; total+=v; }
}

static long long apply_trade(int r1,int r2,int *cols,int k){
  for(int t=0;t<k;t++){int c=cols[t]; int a=L[r1][c], b=L[r2][c]; L[r1][c]=b; L[r2][c]=a; pos[r1][b]=c; pos[r2][a]=c;}
  long long delta=0;
  for(int x=0;x<n;x++){
    if(x==r1||x==r2) continue;
    int v1=c2of(r1,x), v2=c2of(r2,x);
    delta += (long long)v1-pc[r1][x]; delta += (long long)v2-pc[r2][x];
    pc[r1][x]=pc[x][r1]=v1; pc[r2][x]=pc[x][r2]=v2;
  }
  int v=c2of(r1,r2); delta += (long long)v-pc[r1][r2]; pc[r1][r2]=pc[r2][r1]=v;
  total+=delta;
  return delta;
}

static int find_cycle(int r1,int r2,int *pi,int *cols,int minlen){
  for(int c=0;c<n;c++) pi[c]=pos[r2][L[r1][c]];
  int seen[MAXN]; memset(seen,0,sizeof(int)*n);
  int cstart[MAXN], clen[MAXN], nc=0;
  for(int c=0;c<n;c++){
    if(seen[c]) continue;
    int x=c,len=0; cstart[nc]=c;
    while(!seen[x]){ seen[x]=1; x=pi[x]; len++; }
    clen[nc]=len; nc++;
  }
  int cand[MAXN], ncd=0;
  for(int i=0;i<nc;i++) if(clen[i]>=minlen) cand[ncd++]=i;
  if(!ncd) return 0;
  int pick=cand[rnd()%ncd];
  int len=clen[pick];
  int x=cstart[pick];
  for(int t=0;t<len;t++){ cols[t]=x; x=pi[x]; }
  return len;
}

static void save_best(const char *fn){
  FILE*f=fopen(fn,"w");
  for(int r=0;r<n;r++){for(int c=0;c<n;c++){ if(c) fprintf(f," "); fprintf(f,"%d",L[r][c]);} fprintf(f,"\n");}
  fclose(f);
}

static void load(const char *fn){
  FILE*f=fopen(fn,"r"); if(!f){fprintf(stderr,"no file %s\n",fn);exit(1);}
  for(int r=0;r<n;r++)for(int c=0;c<n;c++) if(fscanf(f,"%d",&L[r][c])!=1){fprintf(stderr,"bad file\n");exit(1);}
  fclose(f);
}

static void build_zn(void){ for(int r=0;r<n;r++)for(int c=0;c<n;c++) L[r][c]=(r+c)%n; }

int main(int argc,char**argv){
  n=atoi(argv[1]);
  rs=strtoull(argv[2],0,10)*2654435761ULL+12345;
  double secs=atof(argv[3]);
  const char*out=argv[4];
  if(argc>5) load(argv[5]); else build_zn();
  recompute_all();
  bestTotal=total; memcpy(bestL,L,sizeof(L));
  fprintf(stderr,"start total=%lld\n",total);
  clock_t t0=clock();
  int pi[MAXN], cols[MAXN];
  long long iters=0;
  double T0=2.0, T1=0.02;
  int saveTick=0;
  while(1){
    if((iters&255)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>secs) break;
    }
    iters++;
    int r1=rnd()%n, r2=rnd()%n;
    if(r1==r2) continue;
    if(r1>r2){int t=r1;r1=r2;r2=t;}
    int minlen = 3;
    if((rnd()%16)==0) minlen = 3+(int)(rnd()%6);
    int k=find_cycle(r1,r2,pi,cols,minlen);
    if(!k) continue;
    long long d=apply_trade(r1,r2,cols,k);
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    double T = T0*pow(T1/T0, el/secs);
    int accept = (d>=0);
    if(!accept){
      double p=exp((double)d/T);
      if((double)(rnd()%1000000)/1000000.0 < p) accept=1;
    }
    if(!accept){
      apply_trade(r1,r2,cols,k); /* undo */
    } else {
      if(total>bestTotal){
        bestTotal=total; memcpy(bestL,L,sizeof(L));
        memcpy(L,bestL,sizeof(L)); /* no-op */
      }
    }
  }
  memcpy(L,bestL,sizeof(L));
  fprintf(stderr,"best=%lld iters=%lld\n",bestTotal,iters);
  save_best(out);
  return 0;
}
