#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAXN 40
static int n;
static int L[MAXN][MAXN];
static int pos[MAXN][MAXN];
static int crow[MAXN][MAXN];
static int cnt[MAXN][MAXN];
static long long total;
static unsigned long long rs = 88172645463325252ULL;
static unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static int rnd(int m){ return (int)(xr()%(unsigned long long)m); }

static void build(void){
  for(int r=0;r<n;r++) for(int c=0;c<n;c++){ pos[r][L[r][c]]=c; crow[c][L[r][c]]=r; }
}
static int paircount(int r,int s){
  int k=0;
  for(int c=0;c<n;c++){
    int x=L[r][c]; int c2=pos[s][x];
    if(c<c2 && L[r][c2]==L[s][c]) k++;
  }
  return k;
}
static void recompute(void){
  total=0;
  for(int r=0;r<n;r++) for(int s=r+1;s<n;s++){ int v=paircount(r,s); cnt[r][s]=v; total+=v; }
}
static inline void setpair(int r,int s,int v){
  if(r>s){ int t=r; r=s; s=t; }
  total += (long long)v - cnt[r][s]; cnt[r][s]=v;
}
static void refresh(int *rows,int k){
  for(int i=0;i<k;i++){ int r=rows[i];
    for(int s=0;s<n;s++) if(s!=r) setpair(r,s,paircount(r,s));
  }
}

static int perm[MAXN], vis[MAXN], cyc[MAXN];
static int mkind, ma, mb, mmask[MAXN], maff[MAXN], mka;
static int g_single=0;

/* kind 0: row trade rows ma,mb over columns with mmask
   kind 1: col trade cols ma,mb over rows with mmask
   kind 2: symbol swap ma<->mb over rows with mmask */
static void apply_swap(void){
  if(mkind==0){
    int r1=ma,r2=mb;
    for(int c=0;c<n;c++) if(mmask[c]){ int t=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=t; }
    for(int c=0;c<n;c++){ pos[r1][L[r1][c]]=c; pos[r2][L[r2][c]]=c; crow[c][L[r1][c]]=r1; crow[c][L[r2][c]]=r2; }
    maff[0]=r1; maff[1]=r2; mka=2;
  } else if(mkind==1){
    int c1=ma,c2=mb, k=0;
    for(int r=0;r<n;r++) if(mmask[r]){
      int t=L[r][c1]; L[r][c1]=L[r][c2]; L[r][c2]=t;
      pos[r][L[r][c1]]=c1; pos[r][L[r][c2]]=c2;
      crow[c1][L[r][c1]]=r; crow[c2][L[r][c2]]=r;
      maff[k++]=r;
    }
    mka=k;
  } else {
    int x=ma,y=mb,k=0;
    for(int r=0;r<n;r++) if(mmask[r]){
      int cx=pos[r][x], cy=pos[r][y];
      L[r][cx]=y; L[r][cy]=x;
      pos[r][y]=cx; pos[r][x]=cy;
      crow[cx][y]=r; crow[cy][x]=r;
      maff[k++]=r;
    }
    mka=k;
  }
}

static int pick_move(void){
  int t=rnd(100);
  mkind = (t<45)?0:((t<90)?1:2);
  for(int i=0;i<n;i++) mmask[i]=0;
  if(mkind==0){
    ma=rnd(n); mb=rnd(n); if(ma==mb) return 0;
    for(int c=0;c<n;c++) perm[c]=pos[mb][L[ma][c]];
    for(int c=0;c<n;c++) vis[c]=0;
    int any=0;
    for(int c0=0;c0<n;c0++) if(!vis[c0]){
      int len=0,c=c0;
      while(!vis[c]){ vis[c]=1; cyc[len++]=c; c=perm[c]; }
      int take = g_single? (rnd(1)>=0) : (rnd(2)==0);
      if(take){ for(int i=0;i<len;i++) mmask[cyc[i]]=1; any=1; if(g_single) return 1; }
    }
    return any;
  } else if(mkind==1){
    ma=rnd(n); mb=rnd(n); if(ma==mb) return 0;
    for(int r=0;r<n;r++) perm[r]=crow[mb][L[r][ma]];
    for(int r=0;r<n;r++) vis[r]=0;
    int any=0;
    for(int r0=0;r0<n;r0++) if(!vis[r0]){
      int len=0,r=r0;
      while(!vis[r]){ vis[r]=1; cyc[len++]=r; r=perm[r]; }
      int take = g_single? (rnd(1)>=0) : (rnd(2)==0);
      if(take){ for(int i=0;i<len;i++) mmask[cyc[i]]=1; any=1; if(g_single) return 1; }
    }
    return any;
  } else {
    ma=rnd(n); mb=rnd(n); if(ma==mb) return 0;
    for(int r=0;r<n;r++) perm[r]=crow[pos[r][ma]][mb];
    for(int r=0;r<n;r++) vis[r]=0;
    int any=0;
    for(int r0=0;r0<n;r0++) if(!vis[r0]){
      int len=0,r=r0;
      while(!vis[r]){ vis[r]=1; cyc[len++]=r; r=perm[r]; }
      int take = g_single? (rnd(1)>=0) : (rnd(2)==0);
      if(take){ for(int i=0;i<len;i++) mmask[cyc[i]]=1; any=1; if(g_single) return 1; }
    }
    return any;
  }
}

static int savebest(const char *fn){
  FILE *f=fopen(fn,"w"); if(!f) return 0;
  for(int r=0;r<n;r++){ for(int c=0;c<n;c++){ if(c) fprintf(f," "); fprintf(f,"%d",L[r][c]); } fprintf(f,"\n"); }
  fclose(f); return 1;
}
static int load(const char *fn){
  FILE *f=fopen(fn,"r"); if(!f) return 0;
  for(int r=0;r<n;r++) for(int c=0;c<n;c++) if(fscanf(f,"%d",&L[r][c])!=1){ fclose(f); return 0; }
  fclose(f); return 1;
}


int main(int argc,char**argv){
  n = atoi(argv[1]);
  long long iters = atoll(argv[2]);
  rs = (unsigned long long)atoll(argv[3])*2654435761ULL + 1234567ULL; if(!rs) rs=1;
  const char *out = argv[5];
  int Lh = atoi(argv[6]);
  int single = atoi(argv[7]); /* 1 = prefer single cycle */
  if(argc>4 && argv[4][0]!='-'){ if(!load(argv[4])){ fprintf(stderr,"load fail\n"); return 1; } }
  else { for(int r=0;r<n;r++) for(int c=0;c<n;c++) L[r][c]=(r+c)%n; }
  build(); recompute();
  long long best=total; savebest(out);
  long long *hist = malloc(sizeof(long long)*Lh);
  for(int i=0;i<Lh;i++) hist[i]=total;
  long long v=0;
  for(long long it=0; it<iters; it++){
    long long before=total;
    if(!pick_move()) continue;
    apply_swap(); refresh(maff,mka);
    long long cur=total;
    long long h = hist[it % Lh];
    int accept = (cur>=before) || (cur>=h);
    if(accept){ if(cur>best){ best=cur; savebest(out);} }
    else { apply_swap(); refresh(maff,mka); }
    if(cur>=h) hist[it % Lh]=cur;
  }
  printf("best %lld\n",best);
  return 0;
}
