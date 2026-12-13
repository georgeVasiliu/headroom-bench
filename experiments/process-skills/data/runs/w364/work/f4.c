#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
#define MAXP 400
static int P0[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int nsh=0, shp[8][7][2];
static void normalize(int c[7][2],int out[7][2]){int mx=99,my=99;for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(int i=0;i<7;i++){out[i][0]=c[i][0]-mx;out[i][1]=c[i][1]-my;}for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){int t=out[i][0];out[i][0]=out[j][0];out[j][0]=t;t=out[i][1];out[i][1]=out[j][1];out[j][1]=t;}}
static int eqs(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static int npl=0, plcell[18000][7], cellstart[NC+1], cellpl[140000];
static int occ[NC], ppc[MAXP][7], npieces=0;
static int cnt[NC], valid[18000];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>11);}
static int bestpieces=0, bestpc[400][7];
static const char* outfn;
static double now(){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static void save(){FILE*f=fopen(outfn,"w");for(int i=0;i<bestpieces;i++){for(int j=0;j<7;j++){if(j)fputc(' ',f);fprintf(f,"%d %d",bestpc[i][j]%N,bestpc[i][j]/N);}fputc('\n',f);}fclose(f);}
static void build(){
  int c[7][2];for(int i=0;i<7;i++){c[i][0]=P0[i][0];c[i][1]=P0[i][1];}
  for(int r=0;r<4;r++){
    if(r){int t[7][2];for(int i=0;i<7;i++){t[i][0]=c[i][1];t[i][1]=-c[i][0];}for(int i=0;i<7;i++){c[i][0]=t[i][0];c[i][1]=t[i][1];}}
    int out[7][2];normalize(c,out);int d=0;for(int s=0;s<nsh;s++)if(eqs(shp[s],out))d=1;if(!d){memcpy(shp[nsh],out,sizeof out);nsh++;}
    int m[7][2];for(int i=0;i<7;i++){m[i][0]=-c[i][0];m[i][1]=c[i][1];}
    normalize(m,out);d=0;for(int s=0;s<nsh;s++)if(eqs(shp[s],out))d=1;if(!d){memcpy(shp[nsh],out,sizeof out);nsh++;}
  }
  for(int s=0;s<nsh;s++)for(int dx=0;dx<N;dx++)for(int dy=0;dy<N;dy++){
    int ok=1;for(int i=0;i<7;i++){int x=shp[s][i][0]+dx,y=shp[s][i][1]+dy;if(x<0||x>=N||y<0||y>=N){ok=0;break;}}
    if(!ok)continue;
    for(int i=0;i<7;i++)plcell[npl][i]=(shp[s][i][1]+dy)*N+shp[s][i][0]+dx;
    npl++;
  }
  for(int i=0;i<=NC;i++)cellstart[i]=0;
  for(int p=0;p<npl;p++)for(int j=0;j<7;j++)cellstart[plcell[p][j]+1]++;
  for(int i=0;i<NC;i++)cellstart[i+1]+=cellstart[i];
  int fill[NC];memcpy(fill,cellstart,sizeof(int)*NC);
  for(int p=0;p<npl;p++)for(int j=0;j<7;j++){int c2=plcell[p][j];cellpl[fill[c2]++]=p;}
}
static void init_counts(){
  for(int v=0;v<NC;v++)cnt[v]=cellstart[v+1]-cellstart[v];
  for(int p=0;p<npl;p++)valid[p]=1;
}
static inline void place_piece(int p){
  for(int j=0;j<7;j++){int u=plcell[p][j];occ[u]=npieces;ppc[npieces][j]=u;}
  npieces++;
  for(int j=0;j<7;j++){int u=plcell[p][j];
    for(int k=cellstart[u];k<cellstart[u+1];k++){int q=cellpl[k];if(valid[q]){valid[q]=0;for(int t=0;t<7;t++)cnt[plcell[q][t]]--;}}}
}
/* MRV greedy */
static int mrv(){
  memset(occ,0xff,sizeof(int)*NC);npieces=0;init_counts();
  while(1){
    int bc=-1,bv=1<<30;
    for(int idx=0;idx<NC;idx++) if(occ[idx]==-1){ if(cnt[idx]<bv){bv=cnt[idx];bc=idx; if(bv==0)break;} }
    if(bc<0)break;
    if(bv==0){occ[bc]=-2;continue;}
    int cand[200],nc2=0;
    for(int k=cellstart[bc];k<cellstart[bc+1];k++){int p=cellpl[k];if(valid[p])cand[nc2++]=p;}
    if(nc2==0){occ[bc]=-2;continue;}
    place_piece(cand[rnd()%nc2]);
  }
  return npieces;
}
/* window B&B */
static int ex0,ex1,ey0,ey1,nodesleft,gplaced,gbest,grem;
static int gseq[400],gseqbest[400],gfound;
static void gdfs(int start){
  if(gplaced+grem/7<=gbest)return;
  if(nodesleft<=0)return;
  nodesleft--;
  int c=-1;
  for(int idx=start;idx<NC;idx++){
    int x=idx%N;
    if(x<ex0){idx+=ex0-x-1;continue;}
    if(x>ex1){idx+=N-x+ex0-1;continue;}
    if(idx/N>ey1)break;
    if(occ[idx]==-1){c=idx;break;}
  }
  if(c<0){if(gplaced>gbest){gbest=gplaced;memcpy(gseqbest,gseq,sizeof(int)*gplaced);gfound=1;}return;}
  int n=cellstart[c+1]-cellstart[c],base=cellstart[c];
  int off=(n>1)?(int)(rnd()%n):0;
  for(int t=0;t<n;t++){
    int p=cellpl[base+((t+off)%n)];int ok=1;
    for(int j=0;j<7;j++){int cc=plcell[p][j],x=cc%N,y=cc/N;
      if(x<ex0||x>ex1||y<ey0||y>ey1){ok=0;break;}
      if(occ[cc]!=-1){ok=0;break;}}
    if(!ok)continue;
    for(int j=0;j<7;j++)occ[plcell[p][j]]=-3;
    gseq[gplaced++]=p;grem-=7;
    gdfs(c+1);
    gplaced--;grem+=7;
    for(int j=0;j<7;j++)occ[plcell[p][j]]=-1;
    if(nodesleft<=0)return;
  }
  {int sv=occ[c];occ[c]=-2;grem--;gdfs(c+1);grem++;occ[c]=sv;}
}
static int remp[200][7],nrem;
static int LNS(int L,int cap){
  int nholes=0,holecells[NC];
  for(int i=0;i<NC;i++)if(occ[i]==-1)holecells[nholes++]=i;
  int cx,cy;unsigned r=rnd();
  if((r%4)!=0&&nholes>0){int h=holecells[rnd()%nholes];cx=h%N;cy=h/N;}
  else{cx=rnd()%N;cy=rnd()%N;}
  int wx0=cx-L/2,wx1=wx0+L-1,wy0=cy-L/2,wy1=wy0+L-1;
  if(wx0<0){wx1-=wx0;wx0=0;}if(wy0<0){wy1-=wy0;wy0=0;}
  if(wx1>N-1){wx0-=wx1-(N-1);wx1=N-1;}if(wy1>N-1){wy0-=wy1-(N-1);wy1=N-1;}
  if(wx0<0)wx0=0;if(wy0<0)wy0=0;
  ex0=wx0-3;if(ex0<0)ex0=0;ex1=wx1+3;if(ex1>N-1)ex1=N-1;
  ey0=wy0-3;if(ey0<0)ey0=0;ey1=wy1+3;if(ey1>N-1)ey1=N-1;
  nrem=0;
  for(int i=0;i<npieces;i++){
    int hit=0;
    for(int j=0;j<7;j++){int cc=ppc[i][j],x=cc%N,y=cc/N;if(x>=wx0&&x<=wx1&&y>=wy0&&y<=wy1){hit=1;break;}}
    if(hit){memcpy(remp[nrem++],ppc[i],sizeof(int)*7);for(int j=0;j<7;j++)occ[ppc[i][j]]=-1;}
  }
  int w=0;
  for(int i=0;i<npieces;i++){
    int keep=1;for(int j=0;j<7;j++)if(occ[ppc[i][j]]!=i){keep=0;break;}
    if(keep){if(w!=i){memcpy(ppc[w],ppc[i],sizeof(int)*7);for(int j=0;j<7;j++)occ[ppc[w][j]]=w;}w++;}
  }
  npieces=w;
  grem=0;
  for(int y=ey0;y<=ey1;y++)for(int x=ex0;x<=ex1;x++)if(occ[y*N+x]==-1)grem++;
  gbest=0;gplaced=0;nodesleft=cap;gfound=0;
  gdfs(ey0*N+ex0);
  if(gbest>=nrem){
    for(int i=0;i<gbest;i++){int p=gseqbest[i];for(int j=0;j<7;j++){int cc=plcell[p][j];occ[cc]=npieces;ppc[npieces][j]=cc;}npieces++;}
    return 1;
  }else{
    for(int i=0;i<nrem;i++){for(int j=0;j<7;j++){int cc=remp[i][j];occ[cc]=npieces;ppc[npieces][j]=cc;}npieces++;}
    return 0;
  }
}

static void load(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f)return;
  int v[14]; int n=0;
  while(1){
    int k=0;
    while(k<14&&fscanf(f,"%d",&v[k])==1)k++;
    if(k<14)break;
    for(int j=0;j<7;j++) bestpc[n][j]=v[2*j+1]*N+v[2*j];
    n++;
  }
  fclose(f);
  if(n>bestpieces)bestpieces=n;
}
int main(int argc,char**argv){
  build();
  double t0=now();
  double T=argc>1?atof(argv[1]):10.0;
  outfn=argc>2?argv[2]:"/work/best.txt";
  if(argc>3) load(argv[3]);
  rs^=(unsigned long long)time(NULL)*2654435761u+(unsigned long long)clock();
  fprintf(stderr,"start best=%d\n",bestpieces);
  memset(occ,0xff,sizeof(int)*NC);npieces=bestpieces;
  for(int i=0;i<bestpieces;i++)for(int j=0;j<7;j++){occ[bestpc[i][j]]=i;ppc[i][j]=bestpc[i][j];}
  long it=0,acc=0,imp=0;
  int stall=0;
  while(now()<t0+T&&bestpieces<315){
    int L=5+(int)(rnd()%3);
    if(stall>4000)L=7+(int)(rnd()%4);
    int cap=3000+(int)(rnd()%9000);
    int r=LNS(L,cap);
    it++;acc+=r;
    if(npieces>bestpieces){bestpieces=npieces;memcpy(bestpc,ppc,sizeof(int)*7*npieces);save();imp++;stall=0;
      fprintf(stderr,"it=%ld best=%d\n",it,bestpieces);
    } else stall++;
  }
  fprintf(stderr,"done it=%ld acc=%ld imp=%ld best=%d\n",it,acc,imp,bestpieces);
  printf("%d\n",bestpieces);
  return 0;
}
