// brute-force max packing with skip budget, first-uncovered-cell rule
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int W,H,budget;
static int plc[5000][7]; static int npl=0;
static int cellpl[400][400]; static int ncellpl[400];
static unsigned char occ[400];
static int best=0; static int cur=0;
static int bestsol[200][7]; static int nsol=0; static int cursol[200][7];
static long long nodes=0, nodelimit=0;
static int done=0;
static void dfs(int budget){
    if(done) return;
    if(nodes++>nodelimit){done=2;return;}
    if(cur>best){best=cur; memcpy(bestsol,cursol,sizeof(cursol)); nsol=cur;}
    int c=-1;
    for(int i=0;i<W*H;i++) if(!occ[i]){c=i;break;}
    if(c<0){ if(cur>best){best=cur; memcpy(bestsol,cursol,sizeof(cursol)); nsol=cur;} if(best*7>=W*H-budget) {} return; }
    // try placements covering c
    for(int k=0;k<ncellpl[c];k++){
        int p=cellpl[c][k];
        int ok=1;
        for(int j=0;j<7;j++) if(occ[plc[p][j]]){ok=0;break;}
        if(!ok) continue;
        for(int j=0;j<7;j++) occ[plc[p][j]]=1;
        memcpy(cursol[cur],plc[p],sizeof(int)*7); cur++;
        dfs(budget);
        cur--;
        for(int j=0;j<7;j++) occ[plc[p][j]]=0;
        if(done) return;
    }
    if(budget>0){
        occ[c]=1; dfs(budget-1); occ[c]=0;
    }
}
int main(int argc,char**argv){
    W=atoi(argv[1]);H=atoi(argv[2]);budget=atoi(argv[3]);
    nodelimit = argc>4? atoll(argv[4]) : 100000000LL;
    int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int ori[8][7][2],no=0; int cur2[7][2];
    for(int i=0;i<7;i++){cur2[i][0]=base[i][0];cur2[i][1]=base[i][1];}
    for(int r=0;r<4;r++){
        int refl[7][2]; for(int i=0;i<7;i++){refl[i][0]=-cur2[i][0];refl[i][1]=cur2[i][1];}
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
    for(int o=0;o<no;o++){
        int mx=0,my=0; for(int i=0;i<7;i++){if(ori[o][i][0]>mx)mx=ori[o][i][0];if(ori[o][i][1]>my)my=ori[o][i][1];}
        for(int dx=0;dx+mx<W;dx++)for(int dy=0;dy+my<H;dy++){
            for(int i=0;i<7;i++) plc[npl][i]=(ori[o][i][1]+dy)*W+(ori[o][i][0]+dx);
            npl++;
        }
    }
    for(int c=0;c<W*H;c++)ncellpl[c]=0;
    for(int p=0;p<npl;p++)for(int j=0;j<7;j++)ncellpl[plc[p][j]]++;
    static int tmp[400][400];
    for(int c=0;c<W*H;c++){ncellpl[c]=0;}
    for(int p=0;p<npl;p++)for(int j=0;j<7;j++){int c=plc[p][j]; cellpl[c][ncellpl[c]++]=p;}
    dfs(budget);
    printf("BOARD %dx%d budget=%d best=%d (cells %d of %d) done=%d nodes=%lld\n",W,H,budget,best,best*7,W*H,done,nodes);
    for(int i=0;i<nsol;i++){for(int j=0;j<7;j++)printf("%d %d ",bestsol[i][j]%W,bestsol[i][j]/W);printf("\n");}
    return 0;
}
