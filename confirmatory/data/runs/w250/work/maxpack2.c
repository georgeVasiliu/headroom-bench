#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int W,H,NC;
static int TORUS=0;
static int shp[8][7][2], nsh=0;
static int np=0;
static int Pc[60000][7];
static int *Cstart,*Clist;
static unsigned char *occ;
static int bestn=0, bestl[400], cur[400], placed=0;
static long long nodes=0, nodelimit=100000000LL;
static int abortf=0;
static double t0,tlim=1e9;
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};

static double nowcpu(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}

static void addshape(int c[7][2]){
  int mx=100,my=100;
  for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
  int t[7][2];
  for(int i=0;i<7;i++){t[i][0]=c[i][0]-mx;t[i][1]=c[i][1]-my;}
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
    if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){
      int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
  for(int s=0;s<nsh;s++){
    int same=1;
    for(int i=0;i<7;i++) if(shp[s][i][0]!=t[i][0]||shp[s][i][1]!=t[i][1]){same=0;break;}
    if(same) return;
  }
  for(int i=0;i<7;i++){shp[nsh][i][0]=t[i][0];shp[nsh][i][1]=t[i][1];}
  nsh++;
}
static void build_shapes(void){
  nsh=0; int cur2[7][2];
  for(int i=0;i<7;i++){cur2[i][0]=base[i][0];cur2[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    int nxt[7][2];
    for(int i=0;i<7;i++){nxt[i][0]=cur2[i][1];nxt[i][1]=-cur2[i][0];}
    for(int i=0;i<7;i++){cur2[i][0]=nxt[i][0];cur2[i][1]=nxt[i][1];}
    addshape(cur2);
    int mir[7][2];
    for(int i=0;i<7;i++){mir[i][0]=-cur2[i][0];mir[i][1]=cur2[i][1];}
    addshape(mir);
  }
}
static void build_placements(void){
  np=0;
  for(int s=0;s<nsh;s++){
    int mx=0,my=0;
    for(int i=0;i<7;i++){if(shp[s][i][0]>mx)mx=shp[s][i][0];if(shp[s][i][1]>my)my=shp[s][i][1];}
    if(TORUS){
      for(int dy=0;dy<H;dy++)for(int dx=0;dx<W;dx++){
        for(int i=0;i<7;i++){int xx=(shp[s][i][0]+dx)%W,yy=(shp[s][i][1]+dy)%H;Pc[np][i]=yy*W+xx;}
        np++;
      }
    } else
    for(int dy=0;dy+my<H;dy++)for(int dx=0;dx+mx<W;dx++){
      for(int i=0;i<7;i++) Pc[np][i]=(shp[s][i][1]+dy)*W+(shp[s][i][0]+dx);
      np++;
    }
  }
}
static void build_csr(void){
  Cstart=calloc(NC+1,sizeof(int));
  for(int p=0;p<np;p++)for(int j=0;j<7;j++) Cstart[Pc[p][j]+1]++;
  for(int c=0;c<NC;c++) Cstart[c+1]+=Cstart[c];
  Clist=malloc(sizeof(int)*(Cstart[NC]+1));
  int *pos=malloc(sizeof(int)*(NC+1));
  memcpy(pos,Cstart,sizeof(int)*(NC+1));
  for(int p=0;p<np;p++)for(int j=0;j<7;j++) Clist[pos[Pc[p][j]]++]=p;
  free(pos);
}
static void dfs(void){
  if(abortf) return;
  if(++nodes>nodelimit){abortf=1;return;}
  if((nodes&8191)==0 && nowcpu()-t0>tlim){abortf=1;return;}
  int nfree=0;
  for(int c=0;c<NC;c++) if(!occ[c]) nfree++;
  if(placed+nfree/7<=bestn) return;
  if(nfree==0){ if(placed>bestn){bestn=placed;memcpy(bestl,cur,sizeof(int)*placed);} return; }
  int bc=-1,bn=1<<30;
  for(int c=0;c<NC;c++){
    if(occ[c]) continue;
    int k=0;
    for(int t=Cstart[c];t<Cstart[c+1];t++){
      int p=Clist[t];int ok=1;
      for(int j=0;j<7;j++) if(occ[Pc[p][j]]){ok=0;break;}
      if(ok){k++;if(k>=bn)break;}
    }
    if(k<bn){bn=k;bc=c;if(k==0)break;}
  }
  int tmp[6000],k=0;
  for(int t=Cstart[bc];t<Cstart[bc+1];t++){
    int p=Clist[t];int ok=1;
    for(int j=0;j<7;j++) if(occ[Pc[p][j]]){ok=0;break;}
    if(ok) tmp[k++]=p;
  }
  for(int i=0;i<k;i++){
    int p=tmp[i];
    for(int j=0;j<7;j++) occ[Pc[p][j]]=1;
    cur[placed++]=p;
    dfs();
    placed--;
    for(int j=0;j<7;j++) occ[Pc[p][j]]=0;
    if(abortf) return;
  }
  occ[bc]=1; /* hole */
  dfs();
  occ[bc]=0;
}
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);
  if(getenv("TORUS")) TORUS=1;
  if(argc>3) tlim=atof(argv[3]);
  NC=W*H;
  occ=calloc(NC,1);
  build_shapes(); build_placements(); build_csr();
  t0=nowcpu();
  dfs();
  printf("%dx%d best=%d (area bound %d) nodes=%lld abort=%d time=%.2f\n",W,H,bestn,NC/7,nodes,abortf,nowcpu()-t0);
  if(argc>4){
    FILE*f=fopen(argv[4],"w");
    for(int i=0;i<bestn;i++){
      for(int j=0;j<7;j++){int c=Pc[bestl[i]][j];fprintf(f,"%d %d%s",c%W,c/W,j<6?" ":"\n");}
    }
    fclose(f);
  }
  return 0;
}
