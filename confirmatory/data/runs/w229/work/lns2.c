#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXPL 40000
typedef struct { int rlo,rhi,clo,chi; unsigned long long m[4]; int cells[7]; } Pl;
static Pl P[MAXPL]; static int npl=0;
static int *cellpl[NC]; static int cellpln[NC];
static unsigned long long occ[N];
static int cur[MAXPL], ncur;
static int bestp=-1; static int bestlist[MAXPL];
static const char*outpath;
static double t0;

static unsigned long long rs=88172645463325252ULL;
static unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static int pcells[8][7][2]; static int nshapes=0;
void norm(int s[7][2], int out[7][2]){
  int mx=1000,my=1000;
  for(int i=0;i<7;i++){ if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1]; }
  for(int i=0;i<7;i++){ out[i][0]=s[i][0]-mx; out[i][1]=s[i][1]-my; }
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
    if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){
      int tx=out[i][0],ty=out[i][1]; out[i][0]=out[j][0]; out[i][1]=out[j][1]; out[j][0]=tx; out[j][1]=ty; }
}
int same(int a[7][2],int b[7][2]){ for(int i=0;i<7;i++) if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1]) return 0; return 1; }

static inline void place(int p){ for(int i=0;i<4;i++) occ[P[p].rlo+i]|=P[p].m[i]; }
static inline void unplace(int p){ for(int i=0;i<4;i++) occ[P[p].rlo+i]&=~P[p].m[i]; }
static inline int fits(int p){
  const Pl*q=&P[p];
  for(int i=0;i<4;i++) if(occ[q->rlo+i]&q->m[i]) return 0;
  return 1;
}
static void writefile(void){
  FILE*f=fopen(outpath,"w");
  for(int i=0;i<bestp;i++){
    int p=bestlist[i];
    for(int k=0;k<7;k++) fprintf(f,"%s%d %d",k?" ":"",P[p].cells[k]/N,P[p].cells[k]%N);
    fprintf(f,"\n");
  }
  fclose(f);
  fprintf(stderr,"best %d at %.2fs\n",bestp,(double)clock()/CLOCKS_PER_SEC-t0);
}

/* window fill: place pieces fully inside window [x0,x1]x[y0,y1] */
static int cand[512], ncand;
static int fillwindow(int x0,int y0,int x1,int y1){
  static unsigned char dead[NC];
  memset(dead,0,sizeof(dead));
  int added=0;
  for(;;){
    int bc=-1,bn=1000000; int bl[64]; int nb=0;
    for(int y=y0;y<=y1;y++) for(int x=x0;x<=x1;x++){
      int c=y*N+x;
      if((occ[y]>>x)&1ULL) continue;
      if(dead[c]) continue;
      int cnt=0; static int cd[64];
      int *L=cellpl[c]; int n=cellpln[c];
      for(int k=0;k<n;k++){
        int p=L[k]; Pl*q=&P[p];
        if(q->clo<x0||q->chi>x1||q->rlo<y0||q->rhi>y1) continue;
        if(!fits(p)) continue;
        cd[cnt++]=p;
        if(cnt>=64) break;
      }
      if(cnt==0){ dead[c]=1; continue; }
      if(cnt<bn){ bn=cnt; bc=c; nb=cnt; memcpy(bl,cd,sizeof(int)*cnt); if(cnt==1) goto placed; }
    }
    placed:
    if(bc<0) break;
    int p=bl[rnd()%(unsigned)nb];
    place(p); cur[ncur++]=p; added++;
  }
  return added;
}

int main(int argc,char**argv){
  const char*inpath=argv[1]; outpath=argv[2];
  double tl=atof(argv[3]);
  t0=(double)clock()/CLOCKS_PER_SEC;
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int c2[7][2], refl[7][2], tmp[7][2];
  for(int i=0;i<7;i++){c2[i][0]=base[i][0];c2[i][1]=base[i][1];}
  for(int rot=0;rot<4;rot++){
    for(int m=0;m<2;m++){
      for(int i=0;i<7;i++){ refl[i][0]= m? -c2[i][0] : c2[i][0]; refl[i][1]=c2[i][1]; }
      int nz[7][2]; norm(refl,nz);
      int dup=0; for(int k=0;k<nshapes;k++) if(same(pcells[k],nz)){dup=1;break;}
      if(!dup){ for(int i=0;i<7;i++){pcells[nshapes][i][0]=nz[i][0];pcells[nshapes][i][1]=nz[i][1];} nshapes++; }
    }
    for(int i=0;i<7;i++){ tmp[i][0]=c2[i][1]; tmp[i][1]=-c2[i][0]; }
    for(int i=0;i<7;i++){ c2[i][0]=tmp[i][0]; c2[i][1]=tmp[i][1]; }
  }
  for(int s=0;s<nshapes;s++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){ if(pcells[s][i][0]>mw)mw=pcells[s][i][0]; if(pcells[s][i][1]>mh)mh=pcells[s][i][1]; }
    for(int dx=0;dx+mw<N;dx++) for(int dy=0;dy+mh<N;dy++){
      Pl*q=&P[npl]; memset(q,0,sizeof(Pl));
      q->clo=dx; q->chi=dx+mw; q->rlo=dy; q->rhi=dy+mh;
      for(int i=0;i<7;i++){
        int x=pcells[s][i][0]+dx, y=pcells[s][i][1]+dy;
        q->m[y-dy]|=1ULL<<x;
        q->cells[i]=y*N+x;
      }
      npl++;
    }
  }
  for(int i=0;i<NC;i++){ cellpl[i]=malloc(sizeof(int)*80); cellpln[i]=0; }
  for(int p=0;p<npl;p++) for(int k=0;k<7;k++){ int c=P[p].cells[k]; if(cellpln[c]<80) cellpl[c][cellpln[c]++]=p; }
  fprintf(stderr,"npl=%d\n",npl);
  /* load initial solution */
  FILE*f=fopen(inpath,"r");
  char line[512]; ncur=0;
  while(fgets(line,sizeof line,f)){
    int v[14]; int k=0; char*tok=strtok(line," \t\n");
    while(tok&&k<14){ v[k++]=atoi(tok); tok=strtok(NULL," \t\n"); }
    if(k<14) continue;
    int cl[7]; for(int i=0;i<7;i++) cl[i]=v[2*i+1]*N+v[2*i];
    int found=-1;
    for(int j=0;j<cellpln[cl[0]];j++){
      int p=cellpl[cl[0]][j]; int ok=1;
      for(int a=0;a<7&&ok;a++){ int hit=0; for(int b=0;b<7;b++) if(P[p].cells[b]==cl[a]){hit=1;break;} if(!hit) ok=0; }
      if(ok){found=p;break;}
    }
    if(found>=0){ cur[ncur++]=found; place(found); }
  }
  fclose(f);
  fprintf(stderr,"loaded %d pieces\n",ncur);
  { int add=fillwindow(0,0,N-1,N-1); fprintf(stderr,"global fill added %d\n",add); }
  bestp=ncur; memcpy(bestlist,cur,sizeof(int)*ncur);
  if(bestp>0) writefile();

  /* LNS */
  long long iters=0;
  while(((double)clock()/CLOCKS_PER_SEC-t0)<tl){
    iters++;
    int w=8+(rnd()%11), h=8+(rnd()%11);
    int x0=rnd()%(N-w+1), y0=rnd()%(N-h+1);
    int x1=x0+w-1, y1=y0+h-1;
    /* remove pieces intersecting window */
    static int removed[64]; int nrem=0;
    int kept=0;
    static int newlist[MAXPL]; int nnew=0;
    for(int i=0;i<ncur;i++){
      int p=cur[i]; int hit=0;
      for(int k=0;k<7;k++){ int c=P[p].cells[k]; int x=c%N,y=c/N; if(x>=x0&&x<=x1&&y>=y0&&y<=y1){hit=1;break;} }
      if(hit){ if(nrem<64) removed[nrem++]=p; unplace(p); }
      else newlist[nnew++]=p;
    }
    int base_n=nnew;
    int ncur_save=ncur; memcpy(cur,newlist,sizeof(int)*nnew); ncur=nnew;
    int bestadd=-1; static int bestcur[MAXPL]; int bestn=0;
    for(int rep=0;rep<6;rep++){
      /* restore state */
      for(int i=ncur;i<ncur+0;i++);
      ncur=base_n;
      int a=fillwindow(x0,y0,x1,y1);
      if(a>bestadd){ bestadd=a; bestn=ncur; memcpy(bestcur,cur,sizeof(int)*ncur); }
      /* undo added */
      for(int i=base_n;i<ncur;i++) unplace(cur[i]);
      ncur=base_n;
    }
    if(bestadd>=0){ memcpy(cur,bestcur,sizeof(int)*bestn); ncur=bestn; for(int i=base_n;i<ncur;i++) place(cur[i]); }
    if(ncur>bestp){
      { int add=fillwindow(0,0,N-1,N-1); fprintf(stderr,"global fill added %d\n",add); }
  bestp=ncur; memcpy(bestlist,cur,sizeof(int)*ncur); writefile();
    } else {
      /* revert: remove current placed, restore removed */
      for(int i=base_n;i<ncur;i++) unplace(cur[i]);
      ncur=ncur_save;
      memcpy(cur,removed,sizeof(int)*nrem); /* not exactly: rebuild below */
      /* rebuild: keep newlist then removed */
      int t=0; for(int i=0;i<base_n;i++) cur[t++]=newlist[i];
      for(int i=0;i<nrem;i++){ cur[t++]=removed[i]; place(removed[i]); }
      ncur=t;
    }
  }
  fprintf(stderr,"done iters=%lld best=%d\n",iters,bestp);
  return 0;
}
