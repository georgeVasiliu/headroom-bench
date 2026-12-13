#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXP 60000
#define MAXCELLS 2600
#define MAXSOL 2000

static int W,H,NC;
static int px[MAXP][7], npl;
static int cstart[MAXCELLS+1];
static int *clist=NULL;
static unsigned char alive[MAXP];
static short cnt[MAXCELLS];
static unsigned char covered[MAXCELLS];
static int U;
static int unc[MAXCELLS], pos[MAXCELLS];
static int sol[MAXSOL], nsol;
static int locBest, locSol[MAXSOL];
static long long nodes, limit;
static unsigned long long seed=88172645463325252ULL;
static clock_t t0;
static double tlimit;
static int abortFlag;
static unsigned long long tiecount=0;

static inline unsigned long long rnd(){
  seed ^= seed<<13; seed ^= seed>>7; seed ^= seed<<17; return seed;
}

static const int PX0[7]={0,0,0,0,1,2,2};
static const int PY0[7]={0,1,2,3,1,0,1};
static int shapes[8][7][2]; static int nshapes=0;

static void gen_shapes(){
  int cur[7][2], tmp[7][2];
  for(int i=0;i<7;i++){cur[i][0]=PX0[i];cur[i][1]=PY0[i];}
  for(int r=0;r<4;r++){
    for(int t=0;t<2;t++){
      int a[7][2];
      for(int i=0;i<7;i++){a[i][0]= t? -cur[i][0]:cur[i][0]; a[i][1]=cur[i][1];}
      int mx=1000,my=1000;
      for(int i=0;i<7;i++){if(a[i][0]<mx)mx=a[i][0]; if(a[i][1]<my)my=a[i][1];}
      for(int i=0;i<7;i++){a[i][0]-=mx;a[i][1]-=my;}
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(a[j][0]<a[i][0]||(a[j][0]==a[i][0]&&a[j][1]<a[i][1])){int t1=a[i][0],t2=a[i][1];a[i][0]=a[j][0];a[i][1]=a[j][1];a[j][0]=t1;a[j][1]=t2;}
      int dup=0;
      for(int s=0;s<nshapes;s++){int eq=1;for(int i=0;i<7;i++) if(shapes[s][i][0]!=a[i][0]||shapes[s][i][1]!=a[i][1]){eq=0;break;} if(eq){dup=1;break;}}
      if(!dup){ for(int i=0;i<7;i++){shapes[nshapes][i][0]=a[i][0];shapes[nshapes][i][1]=a[i][1];} nshapes++; }
    }
    for(int i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
    for(int i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
  }
}

static void build(void){
  npl=0;
  for(int s=0;s<nshapes;s++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){if(shapes[s][i][0]>mw)mw=shapes[s][i][0]; if(shapes[s][i][1]>mh)mh=shapes[s][i][1];}
    for(int dy=0;dy+mh<H;dy++)for(int dx=0;dx+mw<W;dx++){
      for(int i=0;i<7;i++) px[npl][i]=(shapes[s][i][1]+dy)*W+(shapes[s][i][0]+dx);
      npl++;
    }
  }
  for(int c=0;c<NC;c++)cstart[c]=0;
  for(int i=0;i<npl;i++)for(int k=0;k<7;k++)cstart[px[i][k]]++;
  int acc=0;
  for(int c=0;c<NC;c++){int t=cstart[c];cstart[c]=acc;acc+=t;}
  cstart[NC]=acc;
  if(clist) free(clist);
  clist=malloc(sizeof(int)*(acc+8));
  int *fill=malloc(sizeof(int)*NC);
  for(int c=0;c<NC;c++)fill[c]=cstart[c];
  for(int i=0;i<npl;i++) for(int k=0;k<7;k++) clist[fill[px[i][k]]++]=i;
  free(fill);
}

/* key lookup */
static int sk[MAXP][7];
static int order[MAXP];
static int keycmp(const void*a,const void*b){
  int ia=*(const int*)a, ib=*(const int*)b;
  for(int i=0;i<7;i++){ if(sk[ia][i]!=sk[ib][i]) return sk[ia][i]-sk[ib][i]; }
  return 0;
}
static void buildkeys(void){
  for(int q=0;q<npl;q++){
    int a[7];
    for(int k=0;k<7;k++)a[k]=px[q][k];
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(a[j]<a[i]){int t=a[i];a[i]=a[j];a[j]=t;}
    for(int k=0;k<7;k++)sk[q][k]=a[k];
    order[q]=q;
  }
  qsort(order,npl,sizeof(int),keycmp);
}
static int find_pl(int *c7){
  int lo=0,hi=npl-1;
  while(lo<=hi){
    int mid=(lo+hi)/2; int q=order[mid]; int cmp=0;
    for(int i=0;i<7;i++){ if(c7[i]!=sk[q][i]){ cmp=(c7[i]<sk[q][i])?-1:1; break; } }
    if(cmp==0)return q;
    if(cmp<0)hi=mid-1; else lo=mid+1;
  }
  return -1;
}

static int killstack[MAXP];
static int nkill=0;

static inline void rem_unc(int c){ int p=pos[c]; int last=unc[U-1]; unc[p]=last; pos[last]=p; U--; }
static inline void add_unc(int c){ unc[U]=c; pos[c]=U; U++; }

static inline void kill_pl(int q){
  if(!alive[q])return;
  alive[q]=0; killstack[nkill++]=q;
  for(int k=0;k<7;k++) cnt[px[q][k]]--;
}
static inline void place(int q,int *save){
  *save=nkill;
  for(int k=0;k<7;k++){int c=px[q][k]; covered[c]=1; rem_unc(c);}
  for(int k=0;k<7;k++){int c=px[q][k]; for(int j=cstart[c];j<cstart[c+1];j++) kill_pl(clist[j]);}
  sol[nsol++]=q;
}
static inline void unplace(int q,int save){
  for(int k=0;k<7;k++){int c=px[q][k]; covered[c]=0; add_unc(c);}
  for(int j=nkill-1;j>=save;j--){int q2=killstack[j]; alive[q2]=1; for(int k=0;k<7;k++) cnt[px[q2][k]]++;}
  nkill=save; nsol--;
}
static inline void dohole(int c,int *save){
  *save=nkill;
  covered[c]=1; rem_unc(c);
  for(int j=cstart[c];j<cstart[c+1];j++) kill_pl(clist[j]);
}
static inline void unhole(int c,int save){
  covered[c]=0; add_unc(c);
  for(int j=nkill-1;j>=save;j--){int q2=killstack[j]; alive[q2]=1; for(int k=0;k<7;k++) cnt[px[q2][k]]++;}
  nkill=save;
}

/* rebuild state given fixed pieces */
static int fixed[MAXSOL], nfixed;
static void rebuild(){
  for(int c=0;c<NC;c++){covered[c]=0; unc[c]=c; pos[c]=c;}
  U=NC;
  for(int i=0;i<nfixed;i++){int q=fixed[i]; for(int k=0;k<7;k++){int c=px[q][k]; if(!covered[c]){covered[c]=1; rem_unc(c);} }}
  for(int q=0;q<npl;q++){
    int a=1;
    for(int k=0;k<7;k++) if(covered[px[q][k]]){a=0;break;}
    alive[q]=a;
  }
  memset(cnt,0,sizeof(short)*NC);
  for(int q=0;q<npl;q++) if(alive[q]) for(int k=0;k<7;k++) cnt[px[q][k]]++;
  nkill=0;
}

static void rec(){
  if(abortFlag)return;
  if(nsol>locBest){locBest=nsol;memcpy(locSol,sol,sizeof(int)*nsol);}
  if(nsol+U/7<=locBest) return;
  if(++nodes>limit){abortFlag=1;return;}
  int c=-1,bc=10000;
  for(int t=0;t<U;t++){
    int i=unc[t];
    int ci=cnt[i];
    if(ci<bc){bc=ci;c=i;if(ci==0)break;}
    else if(ci==bc){ tiecount++; if((tiecount&7)==0) c=i; }
  }
  if(c<0)return;
  if(bc==0){int save;dohole(c,&save);rec();unhole(c,save);return;}
  int len=cstart[c+1]-cstart[c];
  int off=(len>1)?(int)(rnd()%(unsigned)len):0;
  for(int t=0;t<len;t++){
    int j=cstart[c]+((off+t)%len);
    int q=clist[j];
    if(!alive[q])continue;
    int save;place(q,&save);rec();unplace(q,save);
    if(abortFlag)return;
  }
}

static const char *outfile;
static int bestCount=0; static int bestSol[MAXSOL];
static void savefile(int *s,int n){
  FILE *f=fopen(outfile,"w");
  if(!f)return;
  for(int i=0;i<n;i++){
    int q=s[i];
    for(int k=0;k<7;k++){ int c=px[q][k]; fprintf(f,"%d %d%s",c%W,c/W,(k==6)?"\n":" "); }
  }
  fclose(f);
}

int main(int argc,char**argv){
  if(argc<4){fprintf(stderr,"usage: lns initfile tlimit seed [outfile]\n");return 1;}
  W=47;H=47;NC=W*H;
  tlimit=atof(argv[2]);
  seed = (unsigned long long)strtoull(argv[3],NULL,10)*2654435761ULL+1234567ULL;
  outfile = (argc>4)? argv[4] : "solution.txt";
  gen_shapes();
  build();
  buildkeys();
  /* read init */
  int vals[14*2000]; int nv=0;
  FILE *f=fopen(argv[1],"r");
  if(!f){fprintf(stderr,"cannot open init\n");return 1;}
  int v;
  while(nv<14*2000 && fscanf(f,"%d",&v)==1) vals[nv++]=v;
  fclose(f);
  int npieces=nv/14;
  int cur[MAXSOL], curCount=0;
  for(int i=0;i<npieces;i++){
    int c7[7];
    for(int k=0;k<7;k++){int x=vals[14*i+2*k], y=vals[14*i+2*k+1]; c7[k]=y*W+x;}
    for(int a=0;a<7;a++)for(int b=a+1;b<7;b++) if(c7[b]<c7[a]){int t=c7[a];c7[a]=c7[b];c7[b]=t;}
    int q=find_pl(c7);
    if(q<0){fprintf(stderr,"init piece %d not found\n",i);return 1;}
    cur[curCount++]=q;
  }
  bestCount=curCount; memcpy(bestSol,cur,sizeof(int)*curCount);
  savefile(cur,curCount);
  fprintf(stderr,"init %d pieces\n",curCount);
  t0=clock();
  long long iters=0;
  int lastImp=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit)break;
    iters++;
    /* find uncovered cells of cur */
    static unsigned char cov2[MAXCELLS];
    memset(cov2,0,NC);
    for(int i=0;i<curCount;i++){int q=cur[i];for(int k=0;k<7;k++)cov2[px[q][k]]=1;}
    int holes[MAXCELLS], nh=0;
    for(int c=0;c<NC;c++) if(!cov2[c]) holes[nh++]=c;
    if(nh<=4 && 0){}
    /* choose window */
    int x0,y0,w,h; int bandmode=((int)(rnd()%4))==0;
    if(bandmode){
      if(rnd()&1){ w=W; h=5+(int)(rnd()%6); x0=0; y0=(int)(rnd()%(unsigned)(H-h+1)); }
      else { h=H; w=5+(int)(rnd()%6); y0=0; x0=(int)(rnd()%(unsigned)(W-w+1)); }
    } else if(nh>0 && (rnd()%10)<9){
      int hc=holes[rnd()%(unsigned)nh];
      int cx=hc%W, cy=hc/W;
      w=11+(int)(rnd()%16); h=11+(int)(rnd()%16);
      x0=cx-w/2+(int)(rnd()%3)-1; y0=cy-h/2+(int)(rnd()%3)-1;
    } else {
      w=14+(int)(rnd()%14); h=14+(int)(rnd()%14);
      x0=(int)(rnd()%(unsigned)W); y0=(int)(rnd()%(unsigned)H);
    }
    if(x0<0)x0=0; if(y0<0)y0=0;
    if(x0+w>W)x0=W-w; if(y0+h>H)y0=H-h;
    if(x0<0)x0=0; if(y0<0)y0=0;
    if(w>W)w=W; if(h>H)h=H;
    /* fixed = pieces not intersecting window */
    nfixed=0;
    for(int i=0;i<curCount;i++){
      int q=cur[i]; int inter=0;
      for(int k=0;k<7;k++){int c=px[q][k]; int x=c%W,y=c/W; if(x>=x0&&x<x0+w&&y>=y0&&y<y0+h){inter=1;break;}}
      if(!inter) fixed[nfixed++]=q;
    }
    rebuild();
    locBest=0; nsol=0; nodes=0; abortFlag=0;
    limit=60000;
    rec();
    int newCount=nfixed+locBest;
    if(newCount>=curCount){
      if(newCount>curCount) lastImp=(int)iters;
      for(int i=0;i<nfixed;i++) cur[i]=fixed[i];
      for(int i=0;i<locBest;i++) cur[nfixed+i]=locSol[i];
      curCount=newCount;
      if(curCount>bestCount){ bestCount=curCount; memcpy(bestSol,cur,sizeof(int)*curCount); savefile(cur,curCount);
        fprintf(stderr,"iter %lld count %d el %.2f\n",iters,curCount,(double)(clock()-t0)/CLOCKS_PER_SEC); }
    }
    if((iters%200)==0) fprintf(stderr,"iter %lld best %d cur %d el %.2f\n",iters,bestCount,curCount,(double)(clock()-t0)/CLOCKS_PER_SEC);
  }
  savefile(bestSol,bestCount);
  fprintf(stderr,"final best %d iters %lld\n",bestCount,iters);
  return 0;
}
