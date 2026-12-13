#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
static const int PI[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
typedef struct{int x,y;}Pt;
static Pt shapes[8][7]; static int nsh=0;
static int cmppt(const void*a,const void*b){const Pt*p=a,*q=b;if(p->x!=q->x)return p->x-q->x;return p->y-q->y;}
static int eqs(Pt*a,Pt*b){for(int i=0;i<7;i++)if(a[i].x!=b[i].x||a[i].y!=b[i].y)return 0;return 1;}
static void addshape(Pt*c){Pt t[7],o[7];memcpy(t,c,sizeof t);qsort(t,7,sizeof(Pt),cmppt);
  int mx=t[0].x,my=t[0].y;for(int i=0;i<7;i++){if(t[i].x<mx)mx=t[i].x;if(t[i].y<my)my=t[i].y;}
  for(int i=0;i<7;i++){o[i].x=t[i].x-mx;o[i].y=t[i].y-my;}
  for(int i=0;i<nsh;i++)if(eqs(shapes[i],o))return;memcpy(shapes[nsh],o,sizeof o);nsh++;}
static int npl=0; static int plcell[20000][7];
static int byc_start[NC+1], byc_list[200000];
static int cov[NC];   /* -1 free, else piece slot id */
static int pcell[20000][7]; static int nplaced=0;
static unsigned long long rs=88172645463325252ULL;
static unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int inS[NC]; static int Slist[400]; static int nS=0;
static int rcov[NC]; /* during repack: 1 if covered */
static int rbest; static int rbestp[200][7]; static int rstk[200][7]; static int rstkn=0;
static long long rnodes, rlimit;
static int roder[400];
static int holebudget;
static void repack_dfs(int ptr,int holes){
  if(++rnodes>rlimit) return;
  while(ptr<nS && rcov[Slist[ptr]]) ptr++;
  if(rstkn>rbest){rbest=rstkn;memcpy(rbestp,rstk,sizeof(int)*7*rstkn);}
  if(ptr>=nS) return;
  int free_=0; for(int i=ptr;i<nS;i++) if(!rcov[Slist[i]]) free_++;
  if(rstkn + free_/7 <= rbest) return;
  int c=Slist[ptr];
  int cnt=0; int buf[64];
  for(int i=byc_start[c];i<byc_start[c+1];i++){
    int p=byc_list[i]; if(!inS[plcell[p][0]]) continue; int ok=1;
    for(int k=0;k<7;k++){int cc=plcell[p][k]; if(!inS[cc]||rcov[cc]){ok=0;break;}}
    if(ok) buf[cnt++]=p;
  }
  for(int i=cnt-1;i>0;i--){int j=rnd()%(i+1);int t=buf[i];buf[i]=buf[j];buf[j]=t;}
  for(int q=0;q<cnt;q++){
    int p=buf[q];
    for(int k=0;k<7;k++){rcov[plcell[p][k]]=1;rstk[rstkn][k]=plcell[p][k];}
    rstkn++;
    repack_dfs(ptr+1,holes);
    rstkn--;
    for(int k=0;k<7;k++)rcov[plcell[p][k]]=0;
    if(rnodes>rlimit) return;
  }
  if(holes<holebudget) repack_dfs(ptr+1,holes+1);
}
static void save(){
  FILE*f=fopen("sol.txt","w");
  for(int i=0;i<nplaced;i++){for(int k=0;k<7;k++)fprintf(f,"%d %d ",pcell[i][k]%N,pcell[i][k]/N);fprintf(f,"\n");}
  fclose(f);
}
int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):20.0;
  rs = argc>2?strtoull(argv[2],0,10):88172645463325252ULL;
  rlimit = argc>3?atoll(argv[3]):20000;
  Pt cur[7],tmp[7];for(int i=0;i<7;i++){cur[i].x=PI[i][0];cur[i].y=PI[i][1];}
  for(int r=0;r<4;r++){for(int i=0;i<7;i++){tmp[i].x=cur[i].y;tmp[i].y=-cur[i].x;}memcpy(cur,tmp,sizeof tmp);addshape(cur);
    for(int i=0;i<7;i++){tmp[i].x=-cur[i].x;tmp[i].y=cur[i].y;}addshape(tmp);}
  for(int s=0;s<nsh;s++){int w=0,h=0;for(int i=0;i<7;i++){if(shapes[s][i].x+1>w)w=shapes[s][i].x+1;if(shapes[s][i].y+1>h)h=shapes[s][i].y+1;}
    for(int dx=0;dx+w<=N;dx++)for(int dy=0;dy+h<=N;dy++){for(int i=0;i<7;i++)plcell[npl][i]=(shapes[s][i].y+dy)*N+shapes[s][i].x+dx;npl++;}}
  {int cnt[NC];memset(cnt,0,sizeof cnt);
   for(int p=0;p<npl;p++)for(int k=0;k<7;k++)cnt[plcell[p][k]]++;
   byc_start[0]=0;for(int c=0;c<NC;c++)byc_start[c+1]=byc_start[c]+cnt[c];
   int fill[NC];memcpy(fill,byc_start,sizeof cnt);
   for(int p=0;p<npl;p++)for(int k=0;k<7;k++)byc_list[fill[plcell[p][k]]++]=p;}
  nplaced=0; memset(cov,-1,sizeof cov);
  {FILE*fin=fopen("sol.txt","r");
   if(fin){char line[4096];int v[14];
    while(fgets(line,sizeof line,fin)){
      if(sscanf(line,"%d %d %d %d %d %d %d %d %d %d %d %d %d %d",v,v+1,v+2,v+3,v+4,v+5,v+6,v+7,v+8,v+9,v+10,v+11,v+12,v+13)<14)continue;
      int cells[7];for(int i=0;i<7;i++)cells[i]=v[2*i+1]*N+v[2*i];
      int c0=cells[0];
      for(int i=byc_start[c0];i<byc_start[c0+1];i++){int p=byc_list[i];int m=0;
        for(int k=0;k<7;k++){for(int j=0;j<7;j++)if(plcell[p][j]==cells[k]){m++;break;}}
        if(m==7){for(int k=0;k<7;k++){cov[plcell[p][k]]=nplaced;pcell[nplaced][k]=plcell[p][k];}nplaced++;break;}}
    }fclose(fin);}
   fprintf(stderr,"loaded %d\n",nplaced);}
  if(nplaced==0){
  static int gpcell[20000][7]; int gbest=0;
  for(int rep=0;rep<12;rep++){
  memset(cov,-1,sizeof cov); nplaced=0;
  for(;;){
    int bc=-1,bv=1<<30;
    for(int c=0;c<NC;c++) if(cov[c]<0){
      int k=0;
      for(int i=byc_start[c];i<byc_start[c+1];i++){int p=byc_list[i];int ok=1;for(int kk=0;kk<7;kk++)if(cov[plcell[p][kk]]>=0){ok=0;break;} if(ok)k++;}
      if(k>0&&k<bv){bv=k;bc=c;}
    }
    if(bc<0)break;
    int cnt=0; static int buf[64];
    for(int i=byc_start[bc];i<byc_start[bc+1];i++){int p=byc_list[i];int ok=1;for(int kk=0;kk<7;kk++)if(cov[plcell[p][kk]]>=0){ok=0;break;} if(ok)buf[cnt++]=p;}
    int p=buf[rnd()%cnt];
    for(int k=0;k<7;k++){cov[plcell[p][k]]=nplaced;pcell[nplaced][k]=plcell[p][k];}
    nplaced++;
  }
  if(nplaced>gbest){gbest=nplaced;memcpy(gpcell,pcell,sizeof(int)*7*nplaced);}
  }
  nplaced=gbest; memcpy(pcell,gpcell,sizeof(int)*7*gbest);
  memset(cov,-1,sizeof cov); for(int i=0;i<nplaced;i++)for(int k=0;k<7;k++)cov[pcell[i][k]]=i;
  }
  fprintf(stderr,"init %d\n",nplaced);
  int best=nplaced; save();
  long long cntimp=0,cnteq=0,cntworse=0;
  int stale=0;
  clock_t t0=clock();
  for(long long it=0; ; it++){
    if((it&255)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
    /* choose random rectangle */
    int rw=6+rnd()%7, rh=6+rnd()%7;
    int x0=rnd()%(N-rw+1), y0=rnd()%(N-rh+1);
    /* collect pieces intersecting rectangle */
    static int mark[20000]; static int plist[200];
    int np2=0;
    for(int y=y0;y<y0+rh;y++)for(int x=x0;x<x0+rw;x++){
      int c=y*N+x; int p=cov[c];
      if(p>=0 && !mark[p]){mark[p]=1;plist[np2++]=p;}
    }
    if(np2==0){ for(int i=0;i<np2;i++)mark[plist[i]]=0; continue; }
    /* freed cells */
    memset(inS,0,sizeof inS); nS=0;
    for(int i=0;i<np2;i++)for(int k=0;k<7;k++){int c=pcell[plist[i]][k];if(!inS[c]){inS[c]=1;}}
    for(int y=y0;y<y0+rh;y++)for(int x=x0;x<x0+rw;x++){int c=y*N+x; if(cov[c]<0) inS[c]=1;}
    /* save old pieces (cells) */
    static int oldp[200][7]; for(int i=0;i<np2;i++)memcpy(oldp[i],pcell[plist[i]],sizeof(int)*7);
    /* remove them from cov */
    for(int i=0;i<np2;i++)for(int k=0;k<7;k++)cov[oldp[i][k]]=-1;
    /* free remaining pieces: compact pcell later */
    /* build Slist sorted by cell index */
    nS=0; for(int c=0;c<NC;c++) if(inS[c]) Slist[nS++]=c;
    memset(rcov,0,sizeof rcov); rstkn=0; rnodes=0;
    int nf=0; for(int c=0;c<NC;c++) if(inS[c]) nf++;
    int extra=nf-7*np2; holebudget=extra-7;
    if(holebudget<0){ for(int i=0;i<np2;i++)for(int k=0;k<7;k++)cov[oldp[i][k]]=plist[i]; for(int i=0;i<np2;i++)mark[plist[i]]=0; cntworse++; continue; }
    rbest=np2-1;
    repack_dfs(0,0);
    /* now rebuild pcell: keep pieces not in plist, add rbestp */
    static int newpcell[20000][7]; int nn=0;
    int removed=0;
    for(int i=0;i<nplaced;i++){
      int c0=pcell[i][0]; if(inS[c0]) {removed++; continue;}   /* all cells of a removed piece are in S */
      memcpy(newpcell[nn],pcell[i],sizeof(int)*7); nn++;
    }
    for(int i=0;i<rbest;i++){memcpy(newpcell[nn],rbestp[i],sizeof(int)*7);nn++;}
    if(rbest>np2){ memcpy(pcell,newpcell,sizeof(int)*7*nn); nplaced=nn;
      memset(cov,-1,sizeof cov);
      for(int i=0;i<nplaced;i++)for(int k=0;k<7;k++)cov[pcell[i][k]]=i;
      if(nplaced>best){best=nplaced;save();fprintf(stderr,"it %lld BEST %d\n",it,best);stale=0;cntimp++;} else {stale++;cnteq++;}
    } else {
      for(int i=0;i<np2;i++)for(int k=0;k<7;k++)cov[oldp[i][k]]=plist[i];
      stale++;cntworse++;
    }
    for(int i=0;i<np2;i++)mark[plist[i]]=0;
  }
  fprintf(stderr,"final %d imp %lld eq %lld worse %lld\n",best,cntimp,cnteq,cntworse);
  return 0;
}
