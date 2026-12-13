#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 400000
#define MAXPL 20000

static int orients[8][7][2]; static int nor=0;
static int pl[MAXPL][7]; static int npl=0;
static int cellpl[NC][60]; static int cellpln[NC];
static int pieceid[NC];              /* 0 = free, else piece index+1 */
static int pieces[MAXP][7]; static char live[MAXP]; static int napp=0; static int npieces=0;
static int bestever=-1;
static int stamp[MAXPL]; static int stampct=0;

static struct timespec ts0; static double budget;
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
  return (t.tv_sec-ts0.tv_sec)+(t.tv_nsec-ts0.tv_nsec)*1e-9; }

static unsigned long rs=88172645463325252UL;
static unsigned long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static int rndi(int m){ return (int)(rnd()% (unsigned long)m); }

static void buildorients(void){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2],tmp[7][2],a[7][2];
  for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){ tmp[i][0]=cur[i][1]; tmp[i][1]=-cur[i][0]; }
    for(int i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
    for(int sgn=0;sgn<2;sgn++){
      for(int i=0;i<7;i++){ a[i][0]= sgn? -cur[i][0]:cur[i][0]; a[i][1]=cur[i][1]; }
      int mx=99,my=99;
      for(int i=0;i<7;i++){ if(a[i][0]<mx)mx=a[i][0]; if(a[i][1]<my)my=a[i][1]; }
      for(int i=0;i<7;i++){ a[i][0]-=mx; a[i][1]-=my; }
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
        if(a[j][0]<a[i][0]||(a[j][0]==a[i][0]&&a[j][1]<a[i][1])){
          int t1=a[i][0],t2=a[i][1]; a[i][0]=a[j][0];a[i][1]=a[j][1]; a[j][0]=t1;a[j][1]=t2; }
      int dup=0;
      for(int k=0;k<nor;k++){ int same=1;
        for(int i=0;i<7;i++) if(orients[k][i][0]!=a[i][0]||orients[k][i][1]!=a[i][1]){same=0;break;}
        if(same){dup=1;break;} }
      if(!dup){ for(int i=0;i<7;i++){orients[nor][i][0]=a[i][0];orients[nor][i][1]=a[i][1];} nor++; }
    }
  }
}

static void buildplacements(void){
  int tmp[7];
  for(int o=0;o<nor;o++){
    int w=0,h=0;
    for(int i=0;i<7;i++){ if(orients[o][i][0]+1>w)w=orients[o][i][0]+1; if(orients[o][i][1]+1>h)h=orients[o][i][1]+1; }
    for(int dx=0;dx+w<=N;dx++)for(int dy=0;dy+h<=N;dy++){
      for(int i=0;i<7;i++) tmp[i]=(orients[o][i][0]+dx)*N+(orients[o][i][1]+dy);
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(tmp[j]<tmp[i]){int t=tmp[i];tmp[i]=tmp[j];tmp[j]=t;}
      memcpy(pl[npl],tmp,7*sizeof(int));
      for(int k=0;k<7;k++){ int c=pl[npl][k]; cellpl[c][cellpln[c]++] = npl; }
      npl++;
    }
  }
}

/* ---------- sub solver ---------- */
#define MAXREG 400
static int lid[NC];            /* local id or -1 */
static int reg[MAXREG]; static int regn;
static int rcov[MAXREG];       /* 0 free,1 covered,2 blocked */
static int subpl[4000][7]; static int nsub=0;
static int subcell[MAXREG][200]; static int subcelln[MAXREG];
static int bcnt[4000]; static int avail[MAXREG];
static int bestk,curk; static int bestsel[64],nbsel; static int cursel[64];
static long subnodes; static long sublimit;

static void place_p(int p){
  for(int k=0;k<7;k++){ int c=subpl[p][k]; rcov[c]=1;
    for(int t=0;t<subcelln[c];t++){ int q=subcell[c][t]; if(bcnt[q]++==0){
        for(int kk=0;kk<7;kk++) avail[subpl[q][kk]]--; } } }
}
static void unplace_p(int p){
  for(int k=6;k>=0;k--){ int c=subpl[p][k];
    for(int t=0;t<subcelln[c];t++){ int q=subcell[c][t]; if(--bcnt[q]==0){
        for(int kk=0;kk<7;kk++) avail[subpl[q][kk]]++; } }
    rcov[c]=0; }
}
static void block_c(int c){
  rcov[c]=2;
  for(int t=0;t<subcelln[c];t++){ int q=subcell[c][t]; if(bcnt[q]++==0){
      for(int kk=0;kk<7;kk++) avail[subpl[q][kk]]--; } }
}
static void unblock_c(int c){
  for(int t=0;t<subcelln[c];t++){ int q=subcell[c][t]; if(--bcnt[q]==0){
      for(int kk=0;kk<7;kk++) avail[subpl[q][kk]]++; } }
  rcov[c]=0;
}
static void sdfs(int freecnt){
  if(curk + freecnt/7 <= bestk) return;
  if(++subnodes>sublimit) return;
  int bc=-1,bo=1<<30;
  for(int i=0;i<regn;i++) if(rcov[i]==0){ int av=avail[i]; if(av<bo){bo=av;bc=i; if(av==0)break;} }
  if(bc<0){ if(curk>bestk){ bestk=curk; memcpy(bestsel,cursel,curk*sizeof(int)); nbsel=curk; } return; }
  if(bo==0){ block_c(bc); sdfs(freecnt-1); unblock_c(bc); return; }
  for(int t=0;t<subcelln[bc];t++){
    int p=subcell[bc][t];
    if(bcnt[p]==0){ place_p(p); cursel[curk++]=p; sdfs(freecnt-7); curk--; unplace_p(p); }
  }
  block_c(bc); sdfs(freecnt-1); unblock_c(bc);
}

/* solve region, returns number of pieces found, fills out[] with subpl ids */
static int solve_region(int *out){
  bestk=0; nbsel=0; curk=0; subnodes=0;
  for(int i=0;i<regn;i++){ rcov[i]=0; avail[i]=subcelln[i]; }
  for(int p=0;p<nsub;p++) bcnt[p]=0;
  sdfs(regn);
  memcpy(out,bestsel,bestk*sizeof(int));
  return bestk;
}

static void writepieces(const char*path){
  FILE*f=fopen(path,"w");
  int cnt=0;
  for(int i=0;i<napp;i++) if(live[i]){
    for(int k=0;k<7;k++) fprintf(f,"%d %d ",pieces[i][k]/N,pieces[i][k]%N);
    fprintf(f,"\n"); cnt++;
  }
  fclose(f);
  if(cnt!=npieces) fprintf(stderr,"WARN count mismatch %d %d\n",cnt,npieces);
}

static void loadfile(const char*path){
  FILE*f=fopen(path,"r");
  if(!f){ fprintf(stderr,"no init file\n"); exit(1); }
  int v[14];
  while(1){
    int got=0; char line[512];
    if(!fgets(line,sizeof line,f)) break;
    int n=0; char*p=line;
    while(*p){ while(*p==' '||*p=='\t'||*p=='\n')p++; if(!*p)break; v[n++]=strtol(p,&p,10); }
    if(n<14) continue;
    int c7[7];
    for(int i=0;i<7;i++) c7[i]=v[2*i]*N+v[2*i+1];
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(c7[j]<c7[i]){int t=c7[i];c7[i]=c7[j];c7[j]=t;}
    int ok=1;
    for(int i=0;i<7;i++) if(c7[i]<0||c7[i]>=NC||pieceid[c7[i]]) {ok=0;break;}
    if(!ok) continue;
    memcpy(pieces[napp],c7,7*sizeof(int)); live[napp]=1;
    for(int i=0;i<7;i++) pieceid[c7[i]]=napp+1;
    napp++; npieces++; got=1;
  }
  fclose(f);
  fprintf(stderr,"loaded %d pieces\n",npieces);
}

int main(int argc,char**argv){
  clock_gettime(CLOCK_MONOTONIC,&ts0);
  budget = argc>1?atof(argv[1]):30.0;
  if(argc>2) rs=strtoul(argv[2],0,10)*2654435761UL+12345;
  buildorients(); buildplacements();
  for(int i=0;i<NC;i++) lid[i]=-1;
  fprintf(stderr,"nor=%d npl=%d\n",nor,npl);
  loadfile(argc>3?argv[3]:"/work/p/best2.txt");
  bestever=npieces;
  int wmin=9,wmax=13;
  long iters=0, acc=0, imp=0;
  int removed[200]; int nrem;
  int sel[64];
  while(now()<budget){
    iters++;
    int w=wmin+rndi(wmax-wmin+1);
    int h=wmin+rndi(wmax-wmin+1);
    int cx,cy;
    /* center on a random free cell most of the time */
    int freecount=0;
    for(int i=0;i<NC;i++) if(pieceid[i]==0) freecount++;
    if(freecount>0 && rndi(100)<85){
      int pick=rndi(freecount);
      for(int i=0;i<NC;i++) if(pieceid[i]==0){ if(pick==0){cx=i/N;cy=i%N;break;} pick--; }
    } else { cx=rndi(N); cy=rndi(N); }
    int x0=cx-w/2, y0=cy-h/2;
    if(x0<0)x0=0; if(y0<0)y0=0; if(x0+w>N)x0=N-w; if(y0+h>N)y0=N-h;
    for(int x=x0;x<x0+w;x++)for(int y=y0;y<y0+h;y++) lid[x*N+y]=-2;
    int modeB = (rndi(100)<12) && (w<=10);
    nrem=0;
    for(int i=0;i<napp && nrem<300;i++){ if(!live[i]) continue;
      int in=1, touch=0;
      for(int k=0;k<7;k++){ int c=pieces[i][k]; int x=c/N,y=c%N;
        if(x<x0||x>=x0+w||y<y0||y>=y0+h){ in=0; } else touch=1; }
      if(in || (modeB&&touch)) removed[nrem++]=i;
    }
    if(nrem==0){ for(int x=x0;x<x0+w;x++)for(int y=y0;y<y0+h;y++) lid[x*N+y]=-1; continue; }
    /* mark extra region cells (modeB: cells of removed pieces) */
    if(modeB){ for(int t=0;t<nrem;t++){ int i=removed[t]; for(int k=0;k<7;k++) lid[pieces[i][k]]=-2; } }
    for(int t=0;t<nrem;t++){ int i=removed[t]; live[i]=0; npieces--;
      for(int k=0;k<7;k++) pieceid[pieces[i][k]]=0; }
    regn=0;
    for(int x=0;x<N;x++)for(int y=0;y<N;y++){ int c=x*N+y;
      if(lid[c]==-2){ if(pieceid[c]==0){ lid[c]=regn; reg[regn++]=c; } else lid[c]=-1; } }
    nsub=0;
    if(regn>0 && regn<=MAXREG){
      for(int i=0;i<regn;i++) subcelln[i]=0;
      stampct++;
      for(int i=0;i<regn && nsub<3990;i++){
        int c0=reg[i];
        for(int t=0;t<cellpln[c0];t++){
          int p=cellpl[c0][t];
          if(stamp[p]==stampct) continue;
          stamp[p]=stampct;
          int lc[7],ok=1;
          for(int k=0;k<7;k++){ int l=lid[pl[p][k]]; if(l<0){ok=0;break;} lc[k]=l; }
          if(!ok) continue;
          memcpy(subpl[nsub],lc,7*sizeof(int));
          for(int k=0;k<7;k++){ int c=lc[k]; if(subcelln[c]<200) subcell[c][subcelln[c]++]=nsub; }
          nsub++;
        }
      }
    }
    int oldk=nrem;
    sublimit = 3000;
    int newk = (regn>0&&regn<=MAXREG)? solve_region(sel) : 0;
    if(newk>=oldk && newk>0){
      /* apply */
      for(int t=0;t<newk;t++){
        int p=sel[t];
        int c7[7];
        for(int k=0;k<7;k++){ int l=subpl[p][k]; int c=reg[l]; c7[k]=c; }
        for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(c7[j]<c7[i]){int tt=c7[i];c7[i]=c7[j];c7[j]=tt;}
        for(int k=0;k<7;k++) if(pieceid[c7[k]]){ fprintf(stderr,"OVERLAP BUG\n"); exit(2); }
        memcpy(pieces[napp],c7,7*sizeof(int)); live[napp]=1;
        for(int k=0;k<7;k++) pieceid[c7[k]]=napp+1;
        napp++; npieces++;
      }
      acc++;
      if(npieces>bestever){ bestever=npieces; imp++;
        writepieces("/work/p/best2.txt");
        fprintf(stderr,"improved %d t=%.2f it=%ld\n",npieces,now(),iters);
      }
      if(napp>MAXP-100){ fprintf(stderr,"piecetable full\n"); break; }
    } else {
      /* revert: remove new (none placed), restore removed */
      for(int t=0;t<nrem;t++){ int i=removed[t]; live[i]=1; npieces++;
        for(int k=0;k<7;k++) pieceid[pieces[i][k]]=i+1; }
    }
    for(int i=0;i<regn;i++) lid[reg[i]]=-1;
    for(int x=x0;x<x0+w;x++)for(int y=y0;y<y0+h;y++) lid[x*N+y]=-1;
  }
  writepieces("/work/p/best2.txt");
  fprintf(stderr,"done best=%d iters=%ld acc=%ld t=%.2f\n",bestever,iters,acc,now());
  return 0;
}
