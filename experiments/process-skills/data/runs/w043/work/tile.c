#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define PS 7
static int W,H;
static int nP; static int *pc;
static int **cp; static int *cpn;
static int cov[400];
static int chosen[100];
static int nc_;
static long nodes, nodeLimit;
static int found;
static double t0;
static double now(void){return (double)clock()/CLOCKS_PER_SEC-t0;}

static void dfs(void){
    if(found) return;
    if(++nodes>nodeLimit) return;
    int cell=-1,bv=1<<30;
    for(int i=0;i<W*H;i++){ if(cov[i])continue; int v=0;
        for(int j=0;j<cpn[i];j++){ int q=cp[i][j]; int *d=pc+q*PS; int ok=1;
            for(int k=0;k<PS;k++) if(cov[d[k]]){ok=0;break;} if(ok)v++; }
        if(v<bv){bv=v;cell=i; if(v==0)break;} }
    if(cell<0){ found=1; return; }
    if(bv==0) return;
    int list[64],ln=0;
    for(int j=0;j<cpn[cell];j++){ int q=cp[cell][j]; int *d=pc+q*PS; int ok=1;
        for(int k=0;k<PS;k++) if(cov[d[k]]){ok=0;break;} if(ok) list[ln++]=q; }
    for(int i=0;i<ln;i++){ int p=list[i]; int *d=pc+p*PS;
        for(int k=0;k<PS;k++) cov[d[k]]=1;
        chosen[nc_++]=p;
        dfs();
        nc_--;
        for(int k=0;k<PS;k++) cov[d[k]]=0;
        if(found) return;
        if(nodes>nodeLimit) return;
    }
}

int main(int argc,char**argv){
    t0=(double)clock()/CLOCKS_PER_SEC;
    nodeLimit = argc>5?atol(argv[5]):2000000;
    int P0[PS][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int ori[8][PS][2]; int no=0; int cur[PS][2],tmp[PS][2];
    for(int i=0;i<PS;i++){cur[i][0]=P0[i][0];cur[i][1]=P0[i][1];}
    for(int r=0;r<4;r++){
        for(int i=0;i<PS;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
        memcpy(cur,tmp,sizeof(cur));
        for(int m=0;m<2;m++){ int s[PS][2];
            for(int i=0;i<PS;i++){s[i][0]=m?-cur[i][0]:cur[i][0];s[i][1]=cur[i][1];}
            int mnx=99,mny=99;
            for(int i=0;i<PS;i++){if(s[i][0]<mnx)mnx=s[i][0];if(s[i][1]<mny)mny=s[i][1];}
            for(int i=0;i<PS;i++){s[i][0]-=mnx;s[i][1]-=mny;}
            int dup=0;
            for(int o=0;o<no;o++){int same=1;
                for(int i=0;i<PS;i++){int f=0;for(int j=0;j<PS;j++) if(ori[o][j][0]==s[i][0]&&ori[o][j][1]==s[i][1]){f=1;break;} if(!f){same=0;break;}}
                if(same){dup=1;break;}}
            if(!dup){for(int i=0;i<PS;i++){ori[no][i][0]=s[i][0];ori[no][i][1]=s[i][1];}no++;}
        }
    }
    int wlo=argc>1?atoi(argv[1]):4, whi=argc>2?atoi(argv[2]):16;
    int hlo=argc>3?atoi(argv[3]):4, hhi=argc>4?atoi(argv[4]):16;
    for(W=wlo;W<=whi;W++) for(H=hlo;H<=hhi;H++){
        if((W*H)%PS) { printf("%dx%d: area\n",W,H); continue; }
        if(W<3&&H<3) continue;
        nP=0; pc=malloc(sizeof(int)*PS*2000);
        for(int o=0;o<no;o++){ int mx=0,my=0;
            for(int i=0;i<PS;i++){if(ori[o][i][0]>mx)mx=ori[o][i][0];if(ori[o][i][1]>my)my=ori[o][i][1];}
            for(int dy=0;dy+my<H;dy++)for(int dx=0;dx+mx<W;dx++){
                for(int i=0;i<PS;i++){int x=ori[o][i][0]+dx,y=ori[o][i][1]+dy;pc[nP*PS+i]=y*W+x;}
                nP++; } }
        cpn=calloc(W*H,sizeof(int));
        for(int p=0;p<nP;p++)for(int i=0;i<PS;i++)cpn[pc[p*PS+i]]++;
        cp=malloc(sizeof(int*)*W*H); int *fl=calloc(W*H,sizeof(int));
        for(int c=0;c<W*H;c++)cp[c]=malloc(sizeof(int)*cpn[c]);
        for(int p=0;p<nP;p++)for(int i=0;i<PS;i++){int c=pc[p*PS+i];cp[c][fl[c]++]=p;}
        memset(cov,0,sizeof(cov)); nc_=0; nodes=0; found=0;
        dfs();
        printf("%dx%d: %s (nodes %ld)\n",W,H,found?"TILEABLE":"no",nodes);
        fflush(stdout);
        for(int c=0;c<W*H;c++) free(cp[c]); free(cp); free(cpn); free(pc); free(fl);
    }
    return 0;
}
