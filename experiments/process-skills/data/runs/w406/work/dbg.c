#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NN (N*N)
#define W 35
#define MAXP 400
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }
int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int nsh=0; int sh[8][7][2];
void normsh(int c[7][2], int out[7][2]){int mx=1000,my=1000;for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}int t[7][2];for(int i=0;i<7;i++){t[i][0]=c[i][0]-mx;t[i][1]=c[i][1]-my;}for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}memcpy(out,t,sizeof(t));}
int same(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
void genshapes(void){int cur[7][2];memcpy(cur,base,sizeof(base));int cand[8][7][2];int nc=0;for(int r=0;r<4;r++){int nx[7][2];for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}memcpy(cur,nx,sizeof(cur));int o[7][2];normsh(cur,o);int dup=0;for(int k=0;k<nc;k++)if(same(cand[k],o))dup=1;if(!dup)memcpy(cand[nc++],o,sizeof(o));int rf[7][2];for(int i=0;i<7;i++){rf[i][0]=-cur[i][0];rf[i][1]=cur[i][1];}normsh(rf,o);dup=0;for(int k=0;k<nc;k++)if(same(cand[k],o))dup=1;if(!dup)memcpy(cand[nc++],o,sizeof(o));}nsh=nc;memcpy(sh,cand,sizeof(cand));}
int NP=0; int plcell[20000][7]; unsigned long long plmask[20000][W]; int cstart[NN+1]; int *clist;
unsigned char owner[NN]; unsigned long long occ[W]; int cnt[NN]; int stamp[20000]; int curstamp=0;
int curcell[MAXP][7]; int ncur=0;
static inline int occupied(int c){return (occ[c>>6]>>(c&63))&1ULL;}
static inline void setbit(int c){occ[c>>6]|=1ULL<<(c&63);}
static inline void clrbit(int c){occ[c>>6]&=~(1ULL<<(c&63));}
void buildpl(void){NP=0;for(int s=0;s<nsh;s++){int mw=0,mh=0;for(int i=0;i<7;i++){if(sh[s][i][0]>mw)mw=sh[s][i][0];if(sh[s][i][1]>mh)mh=sh[s][i][1];}for(int dx=0;dx+mw<N;dx++)for(int dy=0;dy+mh<N;dy++){int p=NP;memset(plmask[p],0,sizeof(plmask[p]));for(int i=0;i<7;i++){int x=sh[s][i][0]+dx,y=sh[s][i][1]+dy;int idx=y*N+x;plcell[p][i]=idx;plmask[p][idx>>6]|=1ULL<<(idx&63);}NP++;}}
 int cc[NN];memset(cc,0,sizeof(cc));for(int p=0;p<NP;p++)for(int i=0;i<7;i++)cc[plcell[p][i]]++;cstart[0]=0;for(int c=0;c<NN;c++)cstart[c+1]=cstart[c]+cc[c];clist=malloc(sizeof(int)*(size_t)cstart[NN]);int fill[NN];memcpy(fill,cstart,sizeof(cc));for(int p=0;p<NP;p++)for(int i=0;i<7;i++){int c=plcell[p][i];clist[fill[c]++]=p;}}
static inline int fits(int p){const unsigned long long*m=plmask[p];for(int w=0;w<W;w++)if(m[w]&occ[w])return 0;return 1;}
void place(int p){int id=ncur++;for(int i=0;i<7;i++){int c=plcell[p][i];curcell[id][i]=c;owner[c]=(unsigned char)id;setbit(c);}curstamp++;for(int i=0;i<7;i++){int c=plcell[p][i];for(int k=cstart[c];k<cstart[c+1];k++){int q=clist[k];if(stamp[q]==curstamp)continue;stamp[q]=curstamp;for(int j=0;j<7;j++){int d=plcell[q][j];if(!occupied(d))cnt[d]--;}}}}
int cand[400];
int main(){
 genshapes();buildpl();
 printf("NP=%d nsh=%d maxcnt=%d\n",NP,nsh,cstart[1]-cstart[0]);
 int maxc=0; for(int c=0;c<NN;c++) if(cstart[c+1]-cstart[c]>maxc) maxc=cstart[c+1]-cstart[c];
 printf("max placements per cell=%d\n",maxc);
 memset(occ,0,sizeof(occ)); memset(owner,255,sizeof(owner)); ncur=0;
 for(int c=0;c<NN;c++)cnt[c]=cstart[c+1]-cstart[c];
 int step=0;
 for(;;){
   int bc=-1,bv=1<<30;
   for(int c=0;c<NN;c++){ if(occupied(c))continue; int v=cnt[c]; if(v>0&&v<bv){bv=v;bc=c;if(v==1)break;} }
   if(bc<0)break;
   int nc=0; for(int k=cstart[bc];k<cstart[bc+1];k++){int p=clist[k];if(fits(p))cand[nc++]=p;}
   if(nc==0){cnt[bc]=0;continue;}
   place(cand[rndi(nc)]);
   step++;
   if(step%40==0){
     /* recount check */
     int bad=0;
     for(int c=0;c<NN;c++){ if(occupied(c))continue; int v=0; for(int k=cstart[c];k<cstart[c+1];k++) if(fits(clist[k])) v++; if(v!=cnt[c])bad++; }
     printf("step=%d ncur=%d bv=%d badcnt=%d\n",step,ncur,bv,bad);
   }
 }
 int cov=0; for(int c=0;c<NN;c++) if(occupied(c))cov++;
 printf("final ncur=%d covered=%d\n",ncur,cov);
 return 0;
}
