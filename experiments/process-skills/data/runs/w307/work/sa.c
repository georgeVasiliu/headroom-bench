#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 20

static int L[N][N], posr[N][N], posc[N][N];
static long total;
static unsigned long long rs;

static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>11); }
static inline double rnd01(void){ return (rnd()&0xFFFFFF)/16777216.0; }

static int paircount(int r1,int r2){
  int seen[N*N]; int t=0,c;
  memset(seen,0,sizeof(seen));
  for(c=0;c<N;c++) seen[L[r1][c]*N+L[r2][c]]=1;
  for(c=0;c<N;c++){ int x=L[r1][c],y=L[r2][c]; if(x<y && seen[y*N+x]) t++; }
  return t;
}
static long count_all(void){ long tot=0; int r1,r2; for(r1=0;r1<N;r1++) for(r2=r1+1;r2<N;r2++) tot+=paircount(r1,r2); return tot; }

/* ---------- exact delta machinery ---------- */
static unsigned int colmask[N];      /* per modified row: bitmask of modified columns */
static int modrows[N]; static int nmod;

static inline int partial(int r1,int r2,unsigned int mask){
  int t=0; unsigned int m=mask;
  while(m){ int c=__builtin_ctz(m); m&=m-1;
    int c2=posr[r2][L[r1][c]];
    if(c2!=c && L[r1][c2]==L[r2][c]){ if(c<c2 || !((mask>>c2)&1u)) t++; }
  }
  return t;
}
static int ismod[N];
static long partsum(void){
  long s=0; int a,b;
  for(a=0;a<N;a++) for(b=a+1;b<N;b++) if(ismod[a]||ismod[b]) s+=partial(a,b,colmask[a]|colmask[b]);
  return s;
}

/* ---------- moves: each returns list of (row,col) modified cells via colmask/modrows ---------- */
static int cyc[64][N], cycl[64];
static void collect_cycles(int *perm,int *nc){
  int vis[N]; memset(vis,0,sizeof(vis)); int s,n=0;
  for(s=0;s<N;s++) if(!vis[s]){ int cur=s,len=0; do{ vis[cur]=1; cyc[n][len++]=cur; cur=perm[cur]; }while(cur!=s); cycl[n]=len; n++; }
  *nc=n;
}
static int pick_cycle(int nc){
  int cand[64],ncd=0,i; for(i=0;i<nc;i++) if(cycl[i]>=3) cand[ncd++]=i;
  if(!ncd) return -1; return cand[rnd()%ncd];
}

static int buf[N],bk;
static int type_g; static int ga,gb;

static int gen_move(void){
  int t=rnd()%3; int perm[N],nc,i,r;
  type_g=t;
  if(t==0){ ga=rnd()%N; gb=rnd()%N; if(ga==gb) return 0;
    for(r=0;r<N;r++) perm[r]=posc[posr[r][gb]][ga];
    collect_cycles(perm,&nc); i=pick_cycle(nc); if(i<0) return 0;
    bk=cycl[i]; memcpy(buf,cyc[i],sizeof(int)*bk); return 1; }
  if(t==1){ ga=rnd()%N; gb=rnd()%N; if(ga==gb) return 0;
    for(r=0;r<N;r++) perm[r]=posr[gb][L[ga][r]];
    collect_cycles(perm,&nc); i=pick_cycle(nc); if(i<0) return 0;
    bk=cycl[i]; memcpy(buf,cyc[i],sizeof(int)*bk); return 1; }
  ga=rnd()%N; gb=rnd()%N; if(ga==gb) return 0;
  for(r=0;r<N;r++) perm[r]=posc[gb][L[r][ga]];
  collect_cycles(perm,&nc); i=pick_cycle(nc); if(i<0) return 0;
  bk=cycl[i]; memcpy(buf,cyc[i],sizeof(int)*bk); return 1;
}

/* set colmask/modrows for the current move (call BEFORE and AFTER apply; same set) */
static void set_masks(void){
  int i; nmod=0; for(i=0;i<N;i++){ colmask[i]=0; ismod[i]=0; }
  if(type_g==0){ /* symbol switch a<->b on rows buf[] */
    for(i=0;i<bk;i++){ int r=buf[i]; modrows[nmod]=r; colmask[r]=(1u<<posr[r][ga])|(1u<<posr[r][gb]); ismod[r]=1; nmod++; }
  } else if(type_g==1){ /* row switch rows ga,gb on columns buf[] */
    unsigned int m=0; for(i=0;i<bk;i++) m|=1u<<buf[i];
    modrows[0]=ga; colmask[ga]=m; ismod[ga]=1; modrows[1]=gb; colmask[gb]=m; ismod[gb]=1; nmod=2;
  } else { /* column switch cols ga,gb on rows buf[] */
    for(i=0;i<bk;i++){ int r=buf[i]; modrows[nmod]=r; colmask[r]=(1u<<ga)|(1u<<gb); ismod[r]=1; nmod++; }
  }
}
static void apply_move(void){
  int i;
  if(type_g==0){ int a=ga,b=gb;
    for(i=0;i<bk;i++){ int r=buf[i]; int ca=posr[r][a], cb=posr[r][b];
      L[r][ca]=b; L[r][cb]=a; posr[r][a]=cb; posr[r][b]=ca; posc[ca][b]=r; posc[cb][a]=r; } }
  else if(type_g==1){ int r1=ga,r2=gb;
    for(i=0;i<bk;i++){ int c=buf[i]; int s1=L[r1][c], s2=L[r2][c];
      L[r1][c]=s2; L[r2][c]=s1; posr[r1][s2]=c; posr[r2][s1]=c; posc[c][s1]=r2; posc[c][s2]=r1; } }
  else { int c1=ga,c2=gb;
    for(i=0;i<bk;i++){ int r=buf[i]; int s1=L[r][c1], s2=L[r][c2];
      L[r][c1]=s2; L[r][c2]=s1; posr[r][s1]=c2; posr[r][s2]=c1; posc[c1][s2]=r; posc[c2][s1]=r; } }
}

static void rebuild_pos(void){ int r,c; for(r=0;r<N;r++) for(c=0;c<N;c++){ posr[r][L[r][c]]=c; posc[c][L[r][c]]=r; } }
static void init_cyclic(void){ int r,c; for(r=0;r<N;r++) for(c=0;c<N;c++) L[r][c]=(r+c)%N; rebuild_pos(); }
static void init_dihedral(void){
  int r,c; int ri[N],rj[N];
  for(r=0;r<N;r++){ ri[r]=r%10; rj[r]=r/10; }
  for(r=0;r<N;r++) for(c=0;c<N;c++){ int i=ri[r]+(rj[r]? -ri[c] : ri[c]); i=((i%10)+10)%10; int j=(rj[r]+rj[c])&1; L[r][c]=j*10+i; }
  rebuild_pos();
}
static void randomize(int steps){
  int i; for(i=0;i<steps;i++){ if(gen_move()) apply_move(); }
}

static void write_sol(const char *fn){
  FILE *f=fopen(fn,"w"); int r,c; if(!f) return;
  for(r=0;r<N;r++){ for(c=0;c<N;c++){ if(c) fputc(' ',f); fprintf(f,"%d",L[r][c]); } fputc('\n',f); }
  fclose(f);
}
static long besttotal; static int bestL[N][N]; static const char *OUTFN="/work/curbest.txt";
static void note_best(void){ if(total>besttotal){ besttotal=total; memcpy(bestL,L,sizeof(L)); write_sol(OUTFN); } }

int main(int argc,char **argv){
  unsigned long long seed = argc>1? strtoull(argv[1],0,10): 1;
  double secs = argc>2? atof(argv[2]): 10.0;
  int mode = argc>3? atoi(argv[3]): 1;
  int lahc_len = argc>4? atoi(argv[4]): 5000;
  const char *outfn = argc>5? argv[5] : "/work/curbest.txt";
  const char *loadfn = argc>6? argv[6] : 0;
  int i; rs = seed*6364136223846793005ULL + 1442695040888963407ULL; if(!rs) rs=7;
  for(i=0;i<60;i++) rnd();
  if(mode==3 && loadfn){ FILE*f=fopen(loadfn,"r"); int r,c; for(r=0;r<N;r++) for(c=0;c<N;c++) if(fscanf(f,"%d",&L[r][c])!=1) L[r][c]=0; fclose(f); rebuild_pos(); }
  else if(mode==1) init_dihedral();
  else if(mode==2){ init_dihedral(); randomize(2000); }
  else { init_cyclic(); randomize(30000); }
  total=count_all(); OUTFN=outfn; besttotal=total; memcpy(bestL,L,sizeof(L)); write_sol(OUTFN);
  long *hist=malloc(sizeof(long)*lahc_len); for(i=0;i<lahc_len;i++) hist[i]=total;
  clock_t t0=clock(); long iters=0; int hi=0;
  double T0=1.2, Tmin=0.06, T=T0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>secs) break;
    int cnt2=0;
    while(cnt2<500){ cnt2++;
      if(!gen_move()) continue;
      set_masks(); long oldp=partsum();
      apply_move(); long newp=partsum();
      long nt=total+newp-oldp; long dl=nt-total;
      int acc;
      if(mode==5||mode==3){ acc = (dl>=0) || (rnd01() < exp((double)dl/T)); }
      else { acc = (nt>=total) || (nt>=hist[hi]); }
      if(acc) total=nt; else apply_move();
      hist[hi]=total; hi++; if(hi==lahc_len) hi=0;
      iters++; note_best();
    }
    if(mode==5||mode==3){ T*=0.985; if(T<Tmin){ T=T0; memcpy(L,bestL,sizeof(L)); rebuild_pos(); total=besttotal; } }
  }
  if(mode==6){
    int K = argc>7? atoi(argv[7]) : 15; long noimp; int kk; long rounds=0;
    while(1){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>secs) break;
      memcpy(L,bestL,sizeof(L)); rebuild_pos(); total=besttotal;
      for(kk=0;kk<K;kk++){
        if(!gen_move()) continue;
        set_masks(); long op=partsum(); apply_move(); total += partsum()-op; iters++;
      }
      noimp=0; rounds++;
      while(noimp<3000){
        if(!gen_move()){noimp++;continue;}
        set_masks(); long op=partsum(); apply_move(); long nt=total+partsum()-op;
        iters++;
        if(nt>total){ total=nt; noimp=0; } else { apply_move(); noimp++; }
        if((noimp&511)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>secs) break; }
      }
      note_best();
    }
    printf("ILS rounds=%ld\n",rounds);
  }
  /* greedy polish: accept only strict improvements, many random tries */
  long noimp=0; long lim=4000000;
  while(noimp<lim){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>secs*1.25) break;
    if(!gen_move()){ noimp++; continue; }
    set_masks(); long oldp=partsum(); apply_move(); long newp=partsum();
    long nt=total+newp-oldp;
    if(nt>total){ total=nt; noimp=0; note_best(); }
    else { apply_move(); noimp++; }
  }
  printf("seed=%llu mode=%d len=%d best=%ld iters=%ld\n",seed,mode,lahc_len,besttotal,iters);
  return 0;
}
