// exact max packing in a w x L strip via column DP
// usage: ./strip w L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static int W,L;
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int ori[8][7][2]; static int no=0;
// placements with min col 0: cells (cx,cy) relative, plus maxcol
static int pcell[64][7][2]; static int pmaxcol[64]; static int np=0;
static int cellp[16][64][64]; static int ncellp[16][64]; // cellp[row][?] list

static int bestval;
static int curcount;
static int *dp, *ndp;
static int SZ;
static int *bestpieces; static int *curpieces; static int npc;

// fill column x: masks m0..m3 (occupancy of cols x..x+3), count pieces added
// value stored in ndp[newstate]
static void fill(int x,int m0,int m1,int m2,int m3,int count){
    // find lowest empty row in m0
    int r=-1;
    for(int i=0;i<W;i++) if(!(m0>>i&1)){r=i;break;}
    if(r<0){
        int ns=(m1)|(m2<<W)|(m3<<(2*W));
        if(count>ndp[ns]) ndp[ns]=count;
        return;
    }
    // option: leave empty
    fill(x,m0|(1<<r),m1,m2,m3,count);
    // option: place a piece with min col 0 covering (0,r)
    int n=ncellp[0][r];
    for(int k=0;k<n;k++){
        int p=cellp[0][r][k];
        if(x+pmaxcol[p]>=L) continue;
        int ok=1; int a0=m0,a1=m1,a2=m2,a3=m3;
        for(int i=0;i<7;i++){
            int cx=pcell[p][i][0], cy=pcell[p][i][1];
            if(cy>=W){ok=0;break;}
            int *m = cx==0?&a0:(cx==1?&a1:(cx==2?&a2:&a3));
            if(*m>>cy&1){ok=0;break;}
            *m |= 1<<cy;
        }
        if(!ok) continue;
        fill(x,a0,a1,a2,a3,count+1);
    }
}

int main(int argc,char**argv){
    W=atoi(argv[1]); L=atoi(argv[2]);
    int cur2[7][2];
    for(int i=0;i<7;i++){cur2[i][0]=base[i][0];cur2[i][1]=base[i][1];}
    for(int r=0;r<4;r++){
        int refl[7][2];
        for(int i=0;i<7;i++){refl[i][0]=-cur2[i][0];refl[i][1]=cur2[i][1];}
        int (*arrs[2])[2]={cur2,refl};
        for(int a=0;a<2;a++){
            int mnx=100,mny=100;
            for(int i=0;i<7;i++){if(arrs[a][i][0]<mnx)mnx=arrs[a][i][0];if(arrs[a][i][1]<mny)mny=arrs[a][i][1];}
            int t[7][2]; for(int i=0;i<7;i++){t[i][0]=arrs[a][i][0]-mnx;t[i][1]=arrs[a][i][1]-mny;}
            int dup=0;
            for(int o=0;o<no;o++){int same=1;for(int i=0;i<7;i++){int f=0;for(int j=0;j<7;j++)if(ori[o][j][0]==t[i][0]&&ori[o][j][1]==t[i][1]){f=1;break;}if(!f){same=0;break;}}if(same){dup=1;break;}}
            if(!dup){for(int i=0;i<7;i++){ori[no][i][0]=t[i][0];ori[no][i][1]=t[i][1];}no++;}
        }
        for(int i=0;i<7;i++){int x=cur2[i][0],y=cur2[i][1];cur2[i][0]=y;cur2[i][1]=-x;}
    }
    // build placements: min col 0, within W rows (translate y), maxcol<=3
    for(int o=0;o<no;o++){
        int mnx=100,mny=100,mxx=-100,mxy=-100;
        for(int i=0;i<7;i++){if(ori[o][i][0]<mnx)mnx=ori[o][i][0];if(ori[o][i][1]<mny)mny=ori[o][i][1];if(ori[o][i][0]>mxx)mxx=ori[o][i][0];if(ori[o][i][1]>mxy)mxy=ori[o][i][1];}
        if(mxx-mnx+1>4) continue;
        for(int dy=0;dy+mxy-mny<W;dy++){
            int ok=1;
            for(int i=0;i<7;i++){
                int cy=ori[o][i][1]-mny+dy; if(cy<0||cy>=W){ok=0;break;}
                pcell[np][i][0]=ori[o][i][0]-mnx; pcell[np][i][1]=cy;
            }
            if(!ok) continue;
            pmaxcol[np]=mxx-mnx;
            np++;
        }
    }
    fprintf(stderr,"placements=%d\n",np);
    for(int r=0;r<W;r++) ncellp[0][r]=0;
    for(int p=0;p<np;p++) for(int i=0;i<7;i++) if(pcell[p][i][0]==0){ int r=pcell[p][i][1]; cellp[0][r][ncellp[0][r]++]=p; }
    SZ=1<<(4*W);
    dp=malloc(sizeof(int)*SZ); ndp=malloc(sizeof(int)*SZ);
    for(int i=0;i<SZ;i++) dp[i]=-1;
    dp[0]=0;
    for(int x=0;x<L;x++){
        for(int i=0;i<SZ;i++) ndp[i]=-1;
        for(int s=0;s<SZ;s++){
            if(dp[s]<0) continue;
            int m0=s&((1<<W)-1), m1=(s>>W)&((1<<W)-1), m2=(s>>(2*W))&((1<<W)-1), m3=(s>>(3*W))&((1<<W)-1);
            fill(x,m0,m1,m2,m3,dp[s]);
        }
        int *t=dp; dp=ndp; ndp=t;
    }
    int best=-1;
    for(int s=0;s<SZ;s++) if(dp[s]>best) best=dp[s];
    printf("STRIP w=%d L=%d maxpieces=%d (cells=%d, area=%d)\n",W,L,best,best*7,W*L);
    return 0;
}
