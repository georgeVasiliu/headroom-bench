#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
static int shapes[8][7][2]; static int nsh=0;
#define MAXPL 25000
static int npl=0;
static short plc[MAXPL][7]; static unsigned char plx[MAXPL][7], ply[MAXPL][7];
static int percell_cnt[NC], percell_start[NC]; static int *percell_list;
static char occ[NC];
static int cur[MAXPL]; static int cur_n=0;
static int best[MAXPL]; static int best_n=0;
static int freelist[NC], nfree=0;
static unsigned rnd_state=1;
static double deadline;
static unsigned rnd(){ rnd_state^=rnd_state<<13; rnd_state^=rnd_state>>17; rnd_state^=rnd_state<<5; return rnd_state; }
static double now(){ return (double)clock()/CLOCKS_PER_SEC; }
static int SAMPLE=20;
static int sw[8],sh_[8],soff[8];

static void norm(int c[7][2], int out[7][2]){
  int mx=999,my=999,i;
  for(i=0;i<7;i++){ if(c[i][0]<mx)mx=c[i][0]; if(c[i][1]<my)my=c[i][1]; }
  for(i=0;i<7;i++){ out[i][0]=c[i][0]-mx; out[i][1]=c[i][1]-my; }
  for(int a=0;a<7;a++)for(int b=a+1;b<7;b++) if(out[b][0]<out[a][0]||(out[b][0]==out[a][0]&&out[b][1]<out[a][1])){int t0=out[a][0],t1=out[a][1];out[a][0]=out[b][0];out[a][1]=out[b][1];out[b][0]=t0;out[b][1]=t1;}
}
static int eq(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static void buildshapes(){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int c2[7][2],tmp[7][2],n[7][2];
  memcpy(c2,base,sizeof(c2));
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){tmp[i][0]=c2[i][1];tmp[i][1]=-c2[i][0];}
    memcpy(c2,tmp,sizeof(c2));
    norm(c2,n);{int f=0;for(int k=0;k<nsh;k++)if(eq(shapes[k],n))f=1; if(!f)memcpy(shapes[nsh++],n,sizeof(n));}
    for(int i=0;i<7;i++){tmp[i][0]=-c2[i][0];tmp[i][1]=c2[i][1];}
    norm(tmp,n);{int f=0;for(int k=0;k<nsh;k++)if(eq(shapes[k],n))f=1; if(!f)memcpy(shapes[nsh++],n,sizeof(n));}
  }
}
static void buildplacements(){
  npl=0;
  for(int s=0;s<nsh;s++){sw[s]=0;sh_[s]=0;for(int i=0;i<7;i++){if(shapes[s][i][0]>sw[s])sw[s]=shapes[s][i][0];if(shapes[s][i][1]>sh_[s])sh_[s]=shapes[s][i][1];}soff[s]=0;}
  for(int s=0;s<nsh;s++){
    int w=0,h=0;
    for(int i=0;i<7;i++){if(shapes[s][i][0]>w)w=shapes[s][i][0]; if(shapes[s][i][1]>h)h=shapes[s][i][1];}
    soff[s]=npl;
    for(int oy=0;oy+h<N;oy++)for(int ox=0;ox+w<N;ox++){
      for(int i=0;i<7;i++){int x=ox+shapes[s][i][0],y=oy+shapes[s][i][1]; plc[npl][i]=y*N+x; plx[npl][i]=x; ply[npl][i]=y;}
      npl++;
    }
  }
}
static void buildpercell(){
  for(int i=0;i<NC;i++)percell_cnt[i]=0;
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++)percell_cnt[plc[p][i]]++;
  int tot=0; for(int i=0;i<NC;i++){percell_start[i]=tot; tot+=percell_cnt[i];}
  percell_list=malloc(sizeof(int)*(size_t)npl*7);
  int *fill=calloc(NC,sizeof(int));
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++){int c=plc[p][i]; percell_list[percell_start[c]+fill[c]++]=p;}
  free(fill);
}
static void save(){
  FILE*f=fopen("best2.txt","w");
  for(int k=0;k<best_n;k++){int p=best[k]; for(int j=0;j<7;j++)fprintf(f,"%d %d ",plx[p][j],ply[p][j]); fprintf(f,"\n");}
  fclose(f);
}
static int valid(int p){ for(int j=0;j<7;j++) if(occ[plc[p][j]]) return 0; return 1; }
static void place(int p){ for(int j=0;j<7;j++) occ[plc[p][j]]=1; cur[cur_n++]=p; }
static void unplace(int p){ for(int j=0;j<7;j++) occ[plc[p][j]]=0; }
static void buildfree(){ nfree=0; for(int i=0;i<NC;i++) if(!occ[i]) freelist[nfree++]=i; }
/* MRV fill: sample cells, place at most-constrained */
static void fillmrv(){
  buildfree();
  while(nfree>0){
    int bestcell=-1, bestcnt=999, bestp=-1;
    int tries = nfree<SAMPLE? nfree : SAMPLE;
    for(int t=0;t<tries;t++){
      int k=rnd()%nfree; int i=freelist[k];
      int s=percell_start[i], c=percell_cnt[i], cnt=0, ch=-1;
      int st=rnd()%c;
      for(int q=0;q<c && cnt<4;q++){
        int p=percell_list[s+(q+st)%c];
        if(valid(p)){cnt++; if(ch<0||(rnd()&1)) ch=p;}
      }
      if(cnt<bestcnt){bestcnt=cnt;bestcell=i;bestp=ch; if(cnt<=1)break;}
    }
    if(bestcnt==0){
      /* remove that cell from freelist */
      for(int k=0;k<nfree;k++) if(freelist[k]==bestcell){freelist[k]=freelist[--nfree];break;}
      continue;
    }
    if(bestp<0){ /* shouldn't happen */ break; }
    place(bestp);
    /* lazy compaction */
    int w=0;
    for(int k=0;k<nfree;k++){int i=freelist[k]; if(!occ[i]) freelist[w++]=i;}
    nfree=w;
  }
}
static void loadbest(){ memset(occ,0,sizeof(occ)); cur_n=best_n; memcpy(cur,best,sizeof(int)*best_n); for(int k=0;k<cur_n;k++)for(int j=0;j<7;j++) occ[plc[cur[k]][j]]=1; }
int main(int argc,char**argv){
  double tl = argc>1? atof(argv[1]) : 10.0;
  rnd_state = (argc>2? (unsigned)atoi(argv[2]) : 1)*2654435761u+12345u;
  if(argc>3) SAMPLE=atoi(argv[3]);
  buildshapes(); buildplacements(); buildpercell();
  fprintf(stderr,"shapes %d placements %d\n",nsh,npl);
  deadline=now()+tl;
  memset(occ,0,sizeof(occ)); cur_n=0;
  if(argc>4){ FILE*f=fopen(argv[4],"r"); if(f){ int v[14]; while(1){ int got=0; for(int i=0;i<14;i++){ if(fscanf(f,"%d",&v[i])!=1){got=1;break;} } if(got)break; int cx[7][2]; int mx=99,my=99; for(int i=0;i<7;i++){cx[i][0]=v[2*i];cx[i][1]=v[2*i+1]; if(cx[i][0]<mx)mx=cx[i][0]; if(cx[i][1]<my)my=cx[i][1];} int nn[7][2]; for(int i=0;i<7;i++){nn[i][0]=cx[i][0]-mx;nn[i][1]=cx[i][1]-my;} int si=-1; for(int k=0;k<nsh;k++){ int f2=0; for(int i=0;i<7;i++){int g=0; for(int j=0;j<7;j++) if(shapes[k][j][0]==nn[i][0]&&shapes[k][j][1]==nn[i][1]){g=1;break;} if(!g){f2=1;break;}} if(!f2){si=k;break;} } if(si<0) continue; int id=soff[si]+my*(N-sh_[si])+mx; if(id<0||id>=npl) continue; if(valid(id)) place(id); } fclose(f);} }
  if(cur_n>0){ best_n=cur_n; memcpy(best,cur,sizeof(int)*cur_n); save(); fprintf(stderr,"loaded %d\n",best_n); }
  else fillmrv();
  if(cur_n>best_n){best_n=cur_n; memcpy(best,cur,sizeof(int)*cur_n); save();}
  fprintf(stderr,"initial %d\n",best_n);
  long long iters=0;
  while(now()<deadline){
    iters++;
    int nw = 1 + (rnd()%2);
    for(int q=0;q<nw;q++){
      int wx = 5+rnd()%24, wy = 5+rnd()%24;
      int ox = rnd()%(N-wx+1), oy = rnd()%(N-wy+1);
      int keep=0;
      for(int k=0;k<cur_n;k++){
        int p=cur[k]; int in=0;
        for(int j=0;j<7;j++){int x=plx[p][j],y=ply[p][j]; if(x>=ox&&x<ox+wx&&y>=oy&&y<oy+wy){in=1;break;}}
        if(in) unplace(p); else cur[keep++]=p;
      }
      cur_n=keep;
    }
    fillmrv();
    if(cur_n>best_n){ best_n=cur_n; memcpy(best,cur,sizeof(int)*cur_n); save(); fprintf(stderr,"best %d iters %lld t %.2f\n",best_n,iters,now()); }
    else if(cur_n<best_n) loadbest();
  }
  fprintf(stderr,"final best %d iters %lld\n",best_n,iters);
  return 0;
}
