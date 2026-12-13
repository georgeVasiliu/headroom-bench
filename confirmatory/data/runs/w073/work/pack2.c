#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
typedef unsigned long long u64;
int ori[8][7][2]; int nori=0;
int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
typedef struct{int id,ox,oy,bw,bh,r0,nrows;u64 m[4];int cells[7];}Pl;
Pl pl[20000]; int npl=0;
u64 occ[N];
int active[4000]; int nact=0;
int bestcnt=0,bestlist[4000],bestn=0;
static u64 rs=88172645463325252ULL;
static inline u64 rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndf(){return (rnd()>>11)*(1.0/9007199254740992.0);}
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
      Pl*p=&pl[npl];p->id=o;p->ox=ox;p->oy=oy;p->bw=bw;p->bh=bh;
      int mn=99,mx=-1;
      for(int t=0;t<7;t++){int x=ox+ori[o][t][0],y=oy+ori[o][t][1];p->cells[t]=x*N+y;if(y<mn)mn=y;if(y>mx)mx=y;}
      p->r0=mn;p->nrows=mx-mn+1;for(int k=0;k<4;k++)p->m[k]=0;
      for(int t=0;t<7;t++){int x=p->cells[t]/N,y=p->cells[t]%N;p->m[y-mn]|=1ULL<<x;}
      npl++;
    }
  }
}
/* ------- window DFS ------- */
int wpl[6000],nwpl;            /* placements inside window */
int wcov[256][1200]; int wn[256];  /* placements covering local cell */
int lcell[256]; int lc=0;      /* local cell -> global index */
int gmap[2304];                /* global -> local (-1) */
int st[256];                   /* local cell state: 0 free,1 used,2 wasted */
int wbest; int wbestArr[64],wbestN; int wcur[64],wcurN;
long long wnodes,wnodelim;
int ltot;
void wdfs(){
  wnodes++;
  if(wnodes>wnodelim)return;
  int rem=0;for(int i=0;i<ltot;i++)if(!st[i])rem++;
  if(wcurN+rem/7<=wbest)return;
  if(rem==0){if(wcurN>wbest){wbest=wcurN;memcpy(wbestArr,wcur,sizeof(int)*wcurN);wbestN=wcurN;}return;}
  int bc=-1,bcn=1000000;
  for(int i=0;i<ltot;i++)if(!st[i]){int k=0;
    for(int j=0;j<wn[i];j++){int pi=wpl[wcov[i][j]];Pl*p=&pl[pi];int ok=1;for(int t=0;t<7;t++)if(st[gmap[p->cells[t]]]){ok=0;break;}if(ok)k++;}
    if(k<bcn){bcn=k;bc=i;if(k==0)break;}}
  if(bcn==0){st[bc]=2;wdfs();st[bc]=0;return;}
  for(int j=0;j<wn[bc];j++){int pi=wpl[wcov[bc][j]];Pl*p=&pl[pi];int ok=1;
    for(int t=0;t<7;t++)if(st[gmap[p->cells[t]]]){ok=0;break;}if(!ok)continue;
    for(int t=0;t<7;t++)st[gmap[p->cells[t]]]=1;
    wcur[wcurN++]=pi;wdfs();wcurN--;
    for(int t=0;t<7;t++)st[gmap[p->cells[t]]]=0;
    if(wnodes>wnodelim)return;}
  st[bc]=2;wdfs();st[bc]=0;
}
int solveWindow(int x0,int y0,int w,int h,long long lim){
  lc=0;for(int i=0;i<N*N;i++)gmap[i]=-1;
  for(int x=x0;x<x0+w;x++)for(int y=y0;y<y0+h;y++){int g=x*N+y;if(!(occ[y]>>x&1)){gmap[g]=lc;lcell[lc++]=g;}}
  ltot=lc;nwpl=0;
  for(int i=0;i<npl;i++){Pl*p=&pl[i];
    if(p->ox<x0||p->oy<y0||p->ox+p->bw>=x0+w||p->oy+p->bh>=y0+h)continue;
    int ok=1;for(int t=0;t<7;t++)if(gmap[p->cells[t]]<0){ok=0;break;}
    if(ok)wpl[nwpl++]=i;}
  for(int i=0;i<ltot;i++)wn[i]=0;
  for(int j=0;j<nwpl;j++){Pl*p=&pl[wpl[j]];for(int t=0;t<7;t++){int l=gmap[p->cells[t]];if(wn[l]<1200)wcov[l][wn[l]++]=j;}}
  for(int i=0;i<ltot;i++)st[i]=0;
  wbest=0;wbestN=0;wcurN=0;wnodes=0;wnodelim=lim;
  wdfs();
  return wbest;
}
void greedyInit(){
  static int order[20000];
  for(int i=0;i<npl;i++)order[i]=i;
  for(int i=npl-1;i>0;i--){int j=rnd()%(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
  nact=0;memset(occ,0,sizeof(occ));
  for(int ii=0;ii<npl;ii++){Pl*p=&pl[order[ii]];int ok=1;
    for(int k=0;k<p->nrows;k++)if(occ[p->r0+k]&p->m[k]){ok=0;break;}
    if(ok){for(int k=0;k<p->nrows;k++)occ[p->r0+k]|=p->m[k];active[nact++]=order[ii];}}
}
int main(int argc,char**argv){
  build();
  double tl=atof(argv[1]);
  clock_t t0=clock();
  int nb=atoi(argv[2]);
  for(int s=0;s<nb;s++){greedyInit();
    if(nact>bestcnt){bestcnt=nact;memcpy(bestlist,active,sizeof(int)*nact);bestn=nact;}}
  fprintf(stderr,"init greedy %d\n",bestcnt);
  save("/work/solution.txt",bestlist,bestn);
  int W1=atoi(argv[3]),W2=atoi(argv[4]);
  long long lim=atoll(argv[5]);
  int it=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    it++;
    /* load best into state */
    memset(occ,0,sizeof(occ));nact=bestn;
    for(int i=0;i<bestn;i++){active[i]=bestlist[i];Pl*p=&pl[active[i]];for(int k=0;k<p->nrows;k++)occ[p->r0+k]|=p->m[k];}
    int w=W1+rnd()%(W2-W1+1),h=W1+rnd()%(W2-W1+1);
    int x0=rnd()%(N-w+1),y0=rnd()%(N-h+1);
    u64 wm=0;for(int x=x0;x<x0+w;x++)wm|=1ULL<<x;
    int keep[4000],nk=0,rem[600],nrem=0;
    for(int i=0;i<nact;i++){Pl*p=&pl[active[i]];int inter=0;
      for(int k=0;k<p->nrows;k++){int r=p->r0+k;if(r>=y0&&r<y0+h&&(p->m[k]&wm)){inter=1;break;}}
      if(inter)rem[nrem++]=active[i];else keep[nk++]=active[i];}
    for(int i=0;i<nrem;i++){Pl*p=&pl[rem[i]];for(int k=0;k<p->nrows;k++)occ[p->r0+k]&=~p->m[k];}
    int got=solveWindow(x0,y0,w,h,lim);
    if(nk+got>bestcnt){
      bestn=nk+got;for(int i=0;i<nk;i++)bestlist[i]=keep[i];
      for(int i=0;i<wbestN;i++)bestlist[nk+i]=wbestArr[i];
      bestcnt=bestn;save("/work/solution.txt",bestlist,bestn);
      fprintf(stderr,"it %d best %d (win %dx%d at %d,%d got %d/%d)\n",it,bestcnt,w,h,x0,y0,got,nrem);
    }
  }
  fprintf(stderr,"final %d iters %d\n",bestcnt,it);
  save("/work/solution.txt",bestlist,bestn);
  return 0;
}
