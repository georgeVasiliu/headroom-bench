#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
typedef unsigned long long u64;
int ori[8][7][2]; int nori=0;
int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
typedef struct{int id,ox,oy,bw,bh,r0,nrows,idx;u64 m[4];int cells[7];}Pl;
Pl pl[20000]; int npl=0;
int covc[2304][200]; int ncovc[2304];
u64 occ[N];
int active[4000]; int nact=0;
int bestcnt=0,bestlist[4000],bestn=0;
static u64 rs=12345678901234567ULL;
static inline u64 rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
void save(const char*path,int*list,int n){FILE*f=fopen(path,"w");
  for(int i=0;i<n;i++){Pl*p=&pl[list[i]];for(int t=0;t<7;t++){int x=p->ox+ori[p->id][t][0],y=p->oy+ori[p->id][t][1];fprintf(f,"%d %d ",x,y);}fprintf(f,"\n");}
  fclose(f);}
void build(){
  int cur[7][2];for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int refl=0;refl<2;refl++){
      int t[7][2],mx=100,my=100;
      for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];if(refl)x=-x;t[i][0]=x;t[i][1]=y;if(x<mx)mx=x;if(y<my)my=y;}
      int s[7][2];for(int i=0;i<7;i++){s[i][0]=t[i][0]-mx;s[i][1]=t[i][1]-my;}
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(s[i][0]>s[j][0]||(s[i][0]==s[j][0]&&s[i][1]>s[j][1])){int a=s[i][0];s[i][0]=s[j][0];s[j][0]=a;a=s[i][1];s[i][1]=s[j][1];s[j][1]=a;}
      int dup=0;for(int k=0;k<nori;k++){int same=1;for(int i=0;i<7;i++)if(ori[k][i][0]!=s[i][0]||ori[k][i][1]!=s[i][1]){same=0;break;}if(same){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){ori[nori][i][0]=s[i][0];ori[nori][i][1]=s[i][1];}nori++;}
    }
    int t2[7][2];for(int i=0;i<7;i++){t2[i][0]=cur[i][1];t2[i][1]=-cur[i][0];}for(int i=0;i<7;i++){cur[i][0]=t2[i][0];cur[i][1]=t2[i][1];}
  }
  for(int o=0;o<nori;o++){
    int bw=0,bh=0;for(int i=0;i<7;i++){if(ori[o][i][0]>bw)bw=ori[o][i][0];if(ori[o][i][1]>bh)bh=ori[o][i][1];}
    for(int ox=0;ox+bw<N;ox++)for(int oy=0;oy+bh<N;oy++){
      Pl*p=&pl[npl];p->id=o;p->ox=ox;p->oy=oy;p->bw=bw;p->bh=bh;p->idx=npl;
      int mn=99,mx=-1;
      for(int t=0;t<7;t++){int x=ox+ori[o][t][0],y=oy+ori[o][t][1];p->cells[t]=x*N+y;if(y<mn)mn=y;if(y>mx)mx=y;}
      p->r0=mn;p->nrows=mx-mn+1;for(int k=0;k<4;k++)p->m[k]=0;
      for(int t=0;t<7;t++){int x=p->cells[t]/N,y=p->cells[t]%N;p->m[y-mn]|=1ULL<<x;}
      npl++;
    }
  }
  for(int i=0;i<N*N;i++)ncovc[i]=0;
  for(int j=0;j<npl;j++)for(int t=0;t<7;t++){int c=pl[j].cells[t];if(ncovc[c]<200)covc[c][ncovc[c]++]=j;}
}
static inline int fits(Pl*p){for(int k=0;k<p->nrows;k++)if(occ[p->r0+k]&p->m[k])return 0;return 1;}
static inline void put(Pl*p){for(int k=0;k<p->nrows;k++)occ[p->r0+k]|=p->m[k];}
static inline void unput(Pl*p){for(int k=0;k<p->nrows;k++)occ[p->r0+k]&=~p->m[k];}
/* scan-order greedy on region [x0,x1)x[y0,y1) with scoring mode */
int cand[200];int ncand;
int scanGreedy(int x0,int y0,int x1,int y1,int mode){
  for(int y=y0;y<y1;y++)for(int x=x0;x<x1;x++){
    int c=x*N+y; if((occ[y]>>x)&1)continue;
    ncand=0;int bestsc=0,bb[200],nbb=0;
    for(int j=0;j<ncovc[c];j++){Pl*p=&pl[covc[c][j]];
      if(p->ox<x0||p->oy<y0||p->ox+p->bw>=x1||p->oy+p->bh>=y1)continue;
      if(!fits(p))continue;
      if(mode==0){cand[ncand++]=p->idx;}
      else{int sc=0;for(int t=0;t<7;t++){int yy=p->cells[t]%N,xx=p->cells[t]/N;int v=yy*N+xx;if(v>sc)sc=v;}
        if(ncand==0||sc<bestsc){bestsc=sc;nbb=0;bb[nbb++]=p->idx;}
        else if(sc==bestsc)bb[nbb++]=p->idx; ncand=1;}
    }
    if(mode!=0){ncand=nbb;for(int i=0;i<nbb;i++)cand[i]=bb[i];}
    if(ncand==0)continue;
    int pick=cand[rnd()%ncand];
    Pl*p=&pl[pick];put(p);active[nact++]=pick;
  }
  return nact;
}

int loadSol(const char*path){
  FILE*f=fopen(path,"r"); if(!f)return 0;
  char line[512]; int cnt=0;
  while(fgets(line,sizeof(line),f)){
    int v[14]; int k=0; char*p=line;
    while(k<14){ while(*p&&(*p<'0'||*p>'9'))p++; if(!*p)break; int x=0; while(*p>='0'&&*p<='9'){x=x*10+(*p-'0');p++;} v[k++]=x; }
    if(k<14) continue;
    int mx=999,my=999; for(int i=0;i<7;i++){if(v[2*i]<mx)mx=v[2*i]; if(v[2*i+1]<my)my=v[2*i+1];}
    int s2[7][2]; for(int i=0;i<7;i++){s2[i][0]=v[2*i]-mx;s2[i][1]=v[2*i+1]-my;}
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(s2[i][0]>s2[j][0]||(s2[i][0]==s2[j][0]&&s2[i][1]>s2[j][1])){int a=s2[i][0];s2[i][0]=s2[j][0];s2[j][0]=a;a=s2[i][1];s2[i][1]=s2[j][1];s2[j][1]=a;}
    int oi=-1; for(int k2=0;k2<nori;k2++){int same=1;for(int i=0;i<7;i++) if(ori[k2][i][0]!=s2[i][0]||ori[k2][i][1]!=s2[i][1]){same=0;break;} if(same){oi=k2;break;}}
    if(oi<0) continue;
    int fi=-1; for(int j=0;j<npl;j++) if(pl[j].id==oi&&pl[j].ox==mx&&pl[j].oy==my){fi=j;break;}
    if(fi<0) continue;
    bestlist[cnt++]=fi;
  }
  fclose(f);
  return cnt;
}

int main(int argc,char**argv){
  build();
  double tl=atof(argv[1]);
  clock_t t0=clock();
  int mode=atoi(argv[2]);
  bestcnt=loadSol("/work/solution.txt"); bestn=bestcnt;
  { int chk=0; u64 o2[N]; memset(o2,0,sizeof(o2));
    for(int i=0;i<bestn;i++){Pl*p=&pl[bestlist[i]];for(int k=0;k<p->nrows;k++)o2[p->r0+k]|=p->m[k];}
    for(int i=0;i<bestn;i++){Pl*p=&pl[bestlist[i]];for(int t=0;t<7;t++){int x=p->cells[t]/N,y=p->cells[t]%N; if(!((o2[y]>>x)&1))chk=1;}}
    if(chk){bestcnt=0;bestn=0;} }
  fprintf(stderr,"loaded %d\n",bestcnt);
  if(bestcnt==0) return 1;
  /* multi-start greedy */
  int runs=0;
  while(0){
    memset(occ,0,sizeof(occ));nact=0;runs++;
    scanGreedy(0,0,N,N,mode);
    if(nact>bestcnt){bestcnt=nact;memcpy(bestlist,active,sizeof(int)*nact);bestn=nact;}
  }
  fprintf(stderr,"greedy best %d over %d runs\n",bestcnt,runs);
  save("/work/solution.txt",bestlist,bestn);
  int it=0;
  int W1=atoi(argv[3]),W2=atoi(argv[4]);
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    it++;
    memset(occ,0,sizeof(occ));nact=0;
    for(int i=0;i<bestn;i++){active[nact++]=bestlist[i];put(&pl[bestlist[i]]);}
    /* pick a window centred on a hole (or random) */
    int w=W1+rnd()%(W2-W1+1),h=W1+rnd()%(W2-W1+1);
    int cx,cy;
    if(rnd()%4){ int tries=0; do{cx=rnd()%N;cy=rnd()%N;tries++;}while(((occ[cy]>>cx)&1)&&tries<200);}
    else {cx=rnd()%N;cy=rnd()%N;}
    int x0=cx-w/2,y0=cy-h/2; if(x0<0)x0=0;if(y0<0)y0=0;if(x0+w>N)x0=N-w;if(y0+h>N)y0=N-h;
    u64 wm=0;for(int x=x0;x<x0+w;x++)wm|=1ULL<<x;
    int keep[4000],nk=0,rem[600],nrem=0;
    for(int i=0;i<nact;i++){Pl*p=&pl[active[i]];int inter=0;
      for(int k=0;k<p->nrows;k++){int r=p->r0+k;if(r>=y0&&r<y0+h&&(p->m[k]&wm)){inter=1;break;}}
      if(inter)rem[nrem++]=active[i];else keep[nk++]=active[i];}
    for(int i=0;i<nrem;i++)unput(&pl[rem[i]]);
    nact=nk;for(int i=0;i<nk;i++)active[i]=keep[i];
    int before=nact;
    {int ex=4,rx0=x0-ex,ry0=y0-ex,rx1=x0+w+ex,ry1=y0+h+ex;
     if(rx0<0)rx0=0;if(ry0<0)ry0=0;if(rx1>N)rx1=N;if(ry1>N)ry1=N;
     scanGreedy(rx0,ry0,rx1,ry1,mode);}
    if(nact>=before){
      if(nact>bestcnt){bestcnt=nact;memcpy(bestlist,active,sizeof(int)*nact);bestn=nact;
        save("/work/solution.txt",bestlist,bestn);
        fprintf(stderr,"it %d best %d\n",it,bestcnt);}
    }
  }
  fprintf(stderr,"final %d iters %d\n",bestcnt,it);
  save("/work/solution.txt",bestlist,bestn);
  return 0;
}
