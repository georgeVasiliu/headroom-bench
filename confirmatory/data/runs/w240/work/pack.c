#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
static int shapes[8][7][2]; static int nsh=0;
static int npl=0;
#define MAXPL 25000
static short plc[MAXPL][7]; static unsigned short plx[MAXPL][7], ply[MAXPL][7];
static int *pc[MAXPL]; static int pcn[MAXPL];
static int percell_cnt[NC];
static int percell_start[NC];
static int percell_list[NC*200]; 
static char occ[NC];
static int sol[MAXPL]; static int sol_n=0;
static int best[MAXPL]; static int best_n=0;
static int empties=0, maxE=4;
static int freecnt=NC;
static long long nodes=0, nodelimit=0;
static int timeout=0;
static int order_seed=12345;
static unsigned rnd_state=1;
static unsigned rnd(){ rnd_state^=rnd_state<<13; rnd_state^=rnd_state>>17; rnd_state^=rnd_state<<5; return rnd_state; }

static void norm(int c[7][2], int out[7][2]){
  int mx=999,my=999,i;
  for(i=0;i<7;i++){ if(c[i][0]<mx)mx=c[i][0]; if(c[i][1]<my)my=c[i][1]; }
  for(i=0;i<7;i++){ out[i][0]=c[i][0]-mx; out[i][1]=c[i][1]-my; }
  // sort
  for(int a=0;a<7;a++)for(int b=a+1;b<7;b++) if(out[b][0]<out[a][0]||(out[b][0]==out[a][0]&&out[b][1]<out[a][1])){int t0=out[a][0],t1=out[a][1];out[a][0]=out[b][0];out[a][1]=out[b][1];out[b][0]=t0;out[b][1]=t1;}
}
static int eq(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static void buildshapes(){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2],tmp[7][2],n[7][2];
  memcpy(cur,base,sizeof(cur));
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
    memcpy(cur,tmp,sizeof(cur));
    norm(cur,n); if(!nsh){memcpy(shapes[nsh++],n,sizeof(n));} else {int f=0;for(int k=0;k<nsh;k++)if(eq(shapes[k],n))f=1; if(!f)memcpy(shapes[nsh++],n,sizeof(n));}
    for(int i=0;i<7;i++){tmp[i][0]=-cur[i][0];tmp[i][1]=cur[i][1];}
    norm(tmp,n); {int f=0;for(int k=0;k<nsh;k++)if(eq(shapes[k],n))f=1; if(!f)memcpy(shapes[nsh++],n,sizeof(n));}
  }
}
static void buildplacements(){
  npl=0;
  for(int s=0;s<nsh;s++){
    int w=0,h=0;
    for(int i=0;i<7;i++){if(shapes[s][i][0]>w)w=shapes[s][i][0]; if(shapes[s][i][1]>h)h=shapes[s][i][1];}
    for(int oy=0;oy+h<N;oy++)for(int ox=0;ox+w<N;ox++){
      if(npl>=MAXPL){fprintf(stderr,"too many\n");exit(1);}
      for(int i=0;i<7;i++){int x=ox+shapes[s][i][0],y=oy+shapes[s][i][1]; plc[npl][i]=y*N+x; plx[npl][i]=x; ply[npl][i]=y;}
      npl++;
    }
  }
}
static void buildpercell(){
  for(int i=0;i<NC;i++)percell_cnt[i]=0;
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++)percell_cnt[plc[p][i]]++;
  int tot=0;
  for(int i=0;i<NC;i++){percell_start[i]=tot; tot+=percell_cnt[i];}
  int *fill=malloc(sizeof(int)*NC); memset(fill,0,sizeof(int)*NC);
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++){int c=plc[p][i]; percell_list[percell_start[c]+fill[c]++]=p;}
  free(fill);
}
static int rec(int start){
  if(timeout) return 0;
  if((++nodes & 1023)==0){ /* time check outside */ }
  int i=start;
  while(i<NC && occ[i]) i++;
  if(i==NC){
    if(sol_n>best_n){ best_n=sol_n; memcpy(best,sol,sizeof(int)*sol_n); fprintf(stderr,"best %d (empties %d) nodes %lld\n",best_n,empties,nodes);}
    return 1;
  }
  if((freecnt/7)+sol_n<=best_n) return 0;
  if(empties>maxE) return 0;
  int s=percell_start[i], e=s+percell_cnt[i];
  // random start offset for diversity
  int cnt=e-s; int off = cnt>1? (int)(rnd()%cnt):0;
  for(int k=0;k<cnt;k++){
    int p=percell_list[s+(k+off)%cnt];
    int ok=1;
    for(int j=0;j<7;j++) if(occ[plc[p][j]]){ok=0;break;}
    if(!ok) continue;
    for(int j=0;j<7;j++) occ[plc[p][j]]=1;
    freecnt-=7; sol[sol_n++]=p;
    int r=rec(i+1);
    sol_n--; freecnt+=7;
    for(int j=0;j<7;j++) occ[plc[p][j]]=0;
    if(timeout) return 0;
    if(r && best_n>0 && best_n==sol_n) { } 
  }
  // leave cell i empty
  empties++; occ[i]=1; freecnt--;
  rec(i+1);
  occ[i]=0; freecnt++; empties--;
  return 0;
}
int main(int argc,char**argv){
  buildshapes(); buildplacements(); buildpercell();
  fprintf(stderr,"shapes %d placements %d\n",nsh,npl);
  long long limit = argc>1? atoll(argv[1]) : 100000000LL;
  int seed = argc>2? atoi(argv[2]) : 1;
  rnd_state = seed*2654435761u+1;
  if(argc>3) maxE=atoi(argv[3]);
  nodes=0; timeout=0; best_n=0; sol_n=0; empties=0; freecnt=NC;
  memset(occ,0,sizeof(occ));
  rec(0);
  fprintf(stderr,"final best %d\n",best_n);
  // write file
  FILE*f=fopen("pack_best.txt","w");
  for(int k=0;k<best_n;k++){int p=best[k]; for(int j=0;j<7;j++){fprintf(f,"%d %d ",plx[p][j],ply[p][j]);} fprintf(f,"\n");}
  fclose(f);
  return 0;
}
