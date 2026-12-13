#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXP 60000
#define MAXCELLS 3000

static int W,H,NC;
static int px[MAXP][7], npl;
static int cstart[MAXCELLS+1];
static int *clist=NULL;
static unsigned char alive[MAXP];
static short cnt[MAXCELLS];
static unsigned char covered[MAXCELLS];
static int U;
static int sol[1200], nsol;
static int best=0; static int bestsol[1200]; static int nbest=0;
static long long nodes, limit;
static int holesMax=4, holesUsed=0;
static unsigned seed=12345;
static double tlimit=10.0;
static clock_t t0;
static int abortFlag=0;
static const char *outfile="best.txt";

static inline int rnd(){ seed = seed*1103515245u + 12345u; return (int)((seed>>9)&0x7fffffff); }

/* piece */
static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};

static int shapes[8][7][2]; static int nshapes=0;

static void gen_shapes(){
  int cur[7][2], tmp[7][2];
  for(int i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
  for(int r=0;r<4;r++){
    for(int t=0;t<2;t++){
      int a[7][2];
      for(int i=0;i<7;i++){a[i][0]= t? -cur[i][0]:cur[i][0]; a[i][1]=cur[i][1];}
      /* normalize */
      int mx=1000,my=1000;
      for(int i=0;i<7;i++){if(a[i][0]<mx)mx=a[i][0]; if(a[i][1]<my)my=a[i][1];}
      for(int i=0;i<7;i++){a[i][0]-=mx;a[i][1]-=my;}
      /* sort */
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(a[j][0]<a[i][0]||(a[j][0]==a[i][0]&&a[j][1]<a[i][1])){int t1=a[i][0],t2=a[i][1];a[i][0]=a[j][0];a[i][1]=a[j][1];a[j][0]=t1;a[j][1]=t2;}
      int dup=0;
      for(int s=0;s<nshapes;s++){int eq=1;for(int i=0;i<7;i++) if(shapes[s][i][0]!=a[i][0]||shapes[s][i][1]!=a[i][1]){eq=0;break;} if(eq){dup=1;break;}}
      if(!dup){ for(int i=0;i<7;i++){shapes[nshapes][i][0]=a[i][0];shapes[nshapes][i][1]=a[i][1];} nshapes++; }
    }
    for(int i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
    for(int i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
  }
}

static int perm[MAXP];
static void build(int shuffle){
  npl=0;
  for(int s=0;s<nshapes;s++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){if(shapes[s][i][0]>mw)mw=shapes[s][i][0]; if(shapes[s][i][1]>mh)mh=shapes[s][i][1];}
    for(int dy=0;dy+mh<H;dy++)for(int dx=0;dx+mw<W;dx++){
      for(int i=0;i<7;i++) px[npl][i]=(shapes[s][i][1]+dy)*W+(shapes[s][i][0]+dx);
      npl++;
    }
  }
  for(int i=0;i<npl;i++)perm[i]=i;
  if(shuffle){ for(int i=npl-1;i>0;i--){int j=rnd()%(i+1);int t=perm[i];perm[i]=perm[j];perm[j]=t;} }
  /* counts */
  for(int c=0;c<NC;c++)cstart[c]=0;
  for(int i=0;i<npl;i++)for(int k=0;k<7;k++)cstart[px[perm[i]][k]]++;
  int acc=0;
  for(int c=0;c<NC;c++){int t=cstart[c];cstart[c]=acc;acc+=t;}
  cstart[NC]=acc;
  if(clist) free(clist);
  clist=malloc(sizeof(int)*(acc+8));
  int *fill=malloc(sizeof(int)*NC);
  for(int c=0;c<NC;c++)fill[c]=cstart[c];
  for(int i=0;i<npl;i++){int q=perm[i]; for(int k=0;k<7;k++) clist[fill[px[q][k]]++]=q;}
  free(fill);
  for(int i=0;i<npl;i++)alive[i]=1;
  for(int c=0;c<NC;c++){covered[c]=0;cnt[c]=cstart[c+1]-cstart[c];}
  U=NC; nsol=0; holesUsed=0;
}

static int killstack[MAXP];
static int nkill=0;

static inline void kill_pl(int q){
  if(!alive[q])return;
  alive[q]=0; killstack[nkill++]=q;
  for(int k=0;k<7;k++) cnt[px[q][k]]--;
}

static inline void place(int q,int *save){
  *save=nkill;
  for(int k=0;k<7;k++){int c=px[q][k]; covered[c]=1; U--;}
  for(int k=0;k<7;k++){int c=px[q][k]; for(int j=cstart[c];j<cstart[c+1];j++) kill_pl(clist[j]);}
  sol[nsol++]=q;
}
static inline void unplace(int q,int save){
  for(int k=0;k<7;k++){int c=px[q][k]; covered[c]=0; U++;}
  for(int j=nkill-1;j>=save;j--){int q2=killstack[j]; alive[q2]=1; for(int k=0;k<7;k++) cnt[px[q2][k]]++;}
  nkill=save; nsol--;
}
static inline void dohole(int c,int *save){
  *save=nkill;
  covered[c]=1; U--;
  for(int j=cstart[c];j<cstart[c+1];j++) kill_pl(clist[j]);
}
static inline void unhole(int c,int save){
  covered[c]=0; U++;
  for(int j=nkill-1;j>=save;j--){int q2=killstack[j]; alive[q2]=1; for(int k=0;k<7;k++) cnt[px[q2][k]]++;}
  nkill=save;
}

static void savebest(){
  if(nsol>best){
    best=nsol; nbest=nsol;
    memcpy(bestsol,sol,sizeof(int)*nsol);
    FILE *f=fopen(outfile,"w");
    for(int i=0;i<nbest;i++){
      for(int k=0;k<7;k++){ int c=bestsol[i]?0:0; (void)c; }
      for(int k=0;k<7;k++){ int c=px[bestsol[i]][k]; fprintf(f,"%d %d%s",c%W,c/W,(k==6)?"\n":" "); }
    }
    fclose(f);
  }
}

static void rec(){
  if(abortFlag)return;
  if(nsol>best) savebest();
  int r=U%7;
  int holesLeft=holesMax-holesUsed;
  if(r>holesLeft){ if(getenv("DBG")) fprintf(stderr,"pruneR nsol=%d U=%d\n",nsol,U); return;}
  if(nsol+(U-r)/7<=best){ if(getenv("DBG")) fprintf(stderr,"pruneB nsol=%d U=%d best=%d\n",nsol,U,best); return;}
  if(++nodes>limit){ abortFlag=1; return; }
  if(((nodes&1023)==0) && ((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit)){ abortFlag=1; return; }
  int c=-1, bc=1000;
  for(int i=0;i<NC;i++){ if(!covered[i] && cnt[i]<bc){bc=cnt[i];c=i; if(bc==0)break;} }
  if(getenv("DBG") && nsol<3) fprintf(stderr,"node nsol=%d U=%d c=%d bc=%d\n",nsol,U,c,bc);
  if(c<0){ if(getenv("DBG")) fprintf(stderr,"c<0 nsol=%d U=%d\n",nsol,U); return;}
  if(bc==0){
    if(holesLeft>0){ int save; dohole(c,&save); holesUsed++; rec(); holesUsed--; unhole(c,save); }
    return;
  }
  for(int j=cstart[c];j<cstart[c+1];j++){
    int q=clist[j];
    if(!alive[q])continue;
    int save; place(q,&save); rec(); unplace(q,save);
    if(abortFlag)return;
  }
  if(holesLeft>0 && U>0){
    int save; dohole(c,&save); holesUsed++; rec(); holesUsed--; unhole(c,save);
  }
}

int main(int argc,char**argv){
  if(argc<2){fprintf(stderr,"usage: pack N holes tlimit seed outfile\n");return 1;}
  int n=atoi(argv[1]); holesMax=atoi(argv[2]); tlimit=atof(argv[3]); seed=atoi(argv[4]); if(argc>5)outfile=argv[5];
  W=H=n; NC=n*n;
  gen_shapes();
  t0=clock();
  double total=tlimit;
  int round=0;
  limit=200000;
  while(1){
    round++;
    build(round>1);
    nodes=0; abortFlag=0; nsol=0; U=NC; holesUsed=0;
    rec();
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    fprintf(stderr,"round %d nodes %lld best %d elapsed %.1f\n",round,nodes,best,el);
    if(best>=(NC-(NC%7? NC%7:0))/7) break; /* perfect */
    if(el>total) break;
    limit*=2;
  }
  return 0;
}
