#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int n;
static int L[48][48], pos[48][48], tt[48][48];
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned long long)m); }

static int paircount(int a,int b){ /* a<b */
  int c=0;
  for(int r=0;r<n;r++){ int r2=pos[b][L[r][a]]; if(r2>r && L[r2][a]==L[r][b]) c++; }
  return c;
}
static void recompute_all(void){
  for(int a=0;a<n;a++)for(int b=a+1;b<n;b++) tt[a][b]=paircount(a,b);
}
static long long total(void){ long long s=0; for(int a=0;a<n;a++)for(int b=a+1;b<n;b++) s+=tt[a][b]; return s; }

/* ---------- brute force order 5 ---------- */
static long long best5=0; static int bestL5[8][8];
static int bf_L[8][8]; static int bf_row[8], bf_col[8];
static void bf_rec(int r,int c){
  if(r==5){
    int cnt=0;
    for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)
      for(int x=0;x<5;x++)for(int y=x+1;y<5;y++)
        if(bf_L[a][x]==bf_L[b][y] && bf_L[a][y]==bf_L[b][x]) cnt++;
    if(cnt>best5){ best5=cnt; memcpy(bestL5,bf_L,sizeof bestL5); }
    return;
  }
  int nr=r, nc=c+1; if(nc==5){ nc=0; nr=r+1; }
  for(int s=0;s<5;s++){
    if((bf_row[r]>>s)&1) continue;
    if((bf_col[c]>>s)&1) continue;
    /* symbol counts: symbol must appear exactly 5 times total; simple check count */
    int used=0; for(int i=0;i<r;i++)for(int j=0;j<5;j++) if(bf_L[i][j]==s) used++;
    for(int j=0;j<c;j++) if(bf_L[r][j]==s) used++;
    if(used>=5) continue;
    bf_L[r][c]=s; bf_row[r]|=1<<s; bf_col[c]|=1<<s;
    bf_rec(nr,nc);
    bf_row[r]&=~(1<<s); bf_col[c]&=~(1<<s);
  }
}

int main(int argc,char**argv){
  if(argc>1 && strcmp(argv[1],"bf5")==0){
    memset(bf_row,0,sizeof bf_row); memset(bf_col,0,sizeof bf_col); memset(bf_L,0,sizeof bf_L);
    bf_rec(0,0);
    printf("maxI5=%lld\n",best5);
    for(int i=0;i<5;i++){for(int j=0;j<5;j++)printf("%d ",bestL5[i][j]);printf("\n");}
    return 0;
  }
  /* SA mode: sa n iters seed initfile outfile T0 T1 */
  n=atoi(argv[1]);
  long long iters=atoll(argv[2]);
  rs=strtoull(argv[3],0,10)*2654435761ULL+12345;
  const char*init=argv[4]; const char*out=argv[5];
  double T0=atof(argv[6]), T1=atof(argv[7]);
  FILE*f=fopen(init,"r");
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){ if(fscanf(f,"%d",&L[i][j])!=1){fprintf(stderr,"bad init\n");return 1;} }
  fclose(f);
  for(int c=0;c<n;c++)for(int r=0;r<n;r++) pos[c][L[r][c]]=r;
  recompute_all();
  long long cur=total(), best=cur;
  static int bestL[48][48]; memcpy(bestL,L,sizeof(int)*48*48);
  int cyc[48]; static int vis[48];
  for(long long it=0;it<iters;it++){
    double T=T0*pow(T1/T0,(double)it/(double)iters);
    int a=rnd(n),b=rnd(n); if(a==b) continue; if(a>b){int z=a;a=b;b=z;}
    memset(vis,0,sizeof(int)*n);
    int nc=0, cand[48];
    for(int r=0;r<n;r++) if(!vis[r]){ int len=0,x=r; while(!vis[x]){vis[x]=1;x=pos[b][L[x][a]];len++;} if(len>=2) cand[nc++]=r; }
    if(!nc) continue;
    int x=cand[rnd(nc)];
    int k=0,r=x; do{ cyc[k++]=r; r=pos[b][L[r][a]]; }while(r!=x);
    long long delta=0;
    for(int c=0;c<n;c++){ if(c==a||c==b) continue;
      int lo,hi; if(a<c){lo=a;hi=c;}else{lo=c;hi=a;} delta-=tt[lo][hi];
      if(b<c){lo=b;hi=c;}else{lo=c;hi=b;} delta-=tt[lo][hi];
    }
    for(int i=0;i<k;i++){ int rr=cyc[i]; int s1=L[rr][a],s2=L[rr][b]; L[rr][a]=s2; L[rr][b]=s1; pos[a][s2]=rr; pos[b][s1]=rr; }
    for(int c=0;c<n;c++){ if(c==a||c==b) continue;
      int lo,hi; if(a<c){lo=a;hi=c;}else{lo=c;hi=a;} delta+=tt[lo][hi]=paircount(lo,hi);
      if(b<c){lo=b;hi=c;}else{lo=c;hi=b;} delta+=tt[lo][hi]=paircount(lo,hi);
    }
    if(delta>=0 || (double)xr()/(double)0xFFFFFFFFFFFFFFFFULL < exp((double)delta/T)){
      cur+=delta;
      if(cur>best){ best=cur; memcpy(bestL,L,sizeof(int)*48*48);
        FILE*g=fopen(out,"w"); for(int i=0;i<n;i++){for(int j=0;j<n;j++)fprintf(g,j?" %d":"%d",L[i][j]);fprintf(g,"\n");} fclose(g);
      }
    } else {
      for(int i=0;i<k;i++){ int rr=cyc[i]; int s1=L[rr][a],s2=L[rr][b]; L[rr][a]=s2; L[rr][b]=s1; pos[a][s2]=rr; pos[b][s1]=rr; }
      for(int c=0;c<n;c++){ if(c==a||c==b) continue;
        int lo,hi; if(a<c){lo=a;hi=c;}else{lo=c;hi=a;} tt[lo][hi]=paircount(lo,hi);
        if(b<c){lo=b;hi=c;}else{lo=c;hi=b;} tt[lo][hi]=paircount(lo,hi);
      }
    }
  }
  printf("best=%lld cur=%lld\n",best,cur);
  return 0;
}
