#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 8
#define NN (N*N)
#define W 2
int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int NP=0; int plcell[2000][7]; unsigned long long plmask[2000][W]; int cstart[NN+1]; int *clist;
unsigned char owner[NN]; unsigned long long occ[W]; int cnt[NN]; int stamp[2000]; int curstamp=0;
static inline int occupied(int c){return (occ[c>>6]>>(c&63))&1ULL;}
static inline void setbit(int c){occ[c>>6]|=1ULL<<(c&63);}
static inline void clrbit(int c){occ[c>>6]&=~(1ULL<<(c&63));}
static inline int fits(int p){const unsigned long long*m=plmask[p];for(int w=0;w<W;w++)if(m[w]&occ[w])return 0;return 1;}
void buildpl(void){
 for(int s=0;s<1;s++){
  int mw=2,mh=3;
  for(int dx=0;dx+mw<N;dx++)for(int dy=0;dy+mh<N;dy++){
    int p=NP;memset(plmask[p],0,sizeof(plmask[p]));
    for(int i=0;i<7;i++){int x=base[i][0]+dx,y=base[i][1]+dy;int idx=y*N+x;plcell[p][i]=idx;plmask[p][idx>>6]|=1ULL<<(idx&63);}
    NP++;
  }
 }
 int cc[NN];memset(cc,0,sizeof(cc));for(int p=0;p<NP;p++)for(int i=0;i<7;i++)cc[plcell[p][i]]++;
 cstart[0]=0;for(int c=0;c<NN;c++)cstart[c+1]=cstart[c]+cc[c];
 clist=malloc(sizeof(int)*(size_t)cstart[NN]);int fill[NN];memcpy(fill,cstart,sizeof(cc));
 for(int p=0;p<NP;p++)for(int i=0;i<7;i++){int c=plcell[p][i];clist[fill[c]++]=p;}
}
void place(int p){int id=0;curstamp++;for(int i=0;i<7;i++){int c=plcell[p][i];setbit(c);}
 for(int i=0;i<7;i++){int c=plcell[p][i];for(int k=cstart[c];k<cstart[c+1];k++){int q=clist[k];if(stamp[q]==curstamp)continue;stamp[q]=curstamp;for(int j=0;j<7;j++){int d=plcell[q][j];if(!occupied(d))cnt[d]--;}}}}
int main(){
 buildpl(); printf("NP=%d\n",NP);
 memset(occ,0,sizeof(occ));for(int c=0;c<NN;c++)cnt[c]=cstart[c+1]-cstart[c];
 int check=0;
 for(int c=0;c<NN;c++){int v=0;for(int k=cstart[c];k<cstart[c+1];k++)if(fits(clist[k]))v++;if(v!=cnt[c])check++;}
 printf("initial bad=%d\n",check);
 place(0);
 check=0;int tot=0;
 for(int c=0;c<NN;c++){if(occupied(c))continue;int v=0;for(int k=cstart[c];k<cstart[c+1];k++)if(fits(clist[k]))v++;if(v!=cnt[c]){check++; if(tot<8){printf("cell %d (%d,%d) cnt=%d actual=%d\n",c,c%N,c/N,cnt[c],v);tot++;}}}
 printf("after place0 bad=%d\n",check);
 place(1);
 check=0;tot=0;
 for(int c=0;c<NN;c++){if(occupied(c))continue;int v=0;for(int k=cstart[c];k<cstart[c+1];k++)if(fits(clist[k]))v++;if(v!=cnt[c]){check++;if(tot<8){printf("cell %d cnt=%d actual=%d\n",c,cnt[c],v);tot++;}}}
 printf("after place1 bad=%d\n",check);
 return 0;
}
