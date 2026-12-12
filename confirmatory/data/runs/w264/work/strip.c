#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int W,H,NC;
static int pcell[6000][7];
static int NP;
static int cpl[600][80], ncpl[600];
static int occ[600];
static int best, bestsol[600], bestn;
static int cur[600], ncur;
static long nodes=0; static clock_t t0; static double tlimit=5.0;
static int stopped=0;

static int ori[8][7][2]; static int nori;

static void build(void){
    int P[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int seen[8][7][2]; int nseen=0;
    int cu[7][2], tmp[7][2];
    for(int i=0;i<7;i++){cu[i][0]=P[i][0];cu[i][1]=P[i][1];}
    for(int r=0;r<4;r++){
        for(int i=0;i<7;i++){tmp[i][0]=cu[i][1];tmp[i][1]=-cu[i][0];}
        for(int i=0;i<7;i++){cu[i][0]=tmp[i][0];cu[i][1]=tmp[i][1];}
        for(int m=0;m<2;m++){
            int cc[7][2];
            for(int i=0;i<7;i++){ cc[i][0]= m? -cu[i][0]:cu[i][0]; cc[i][1]=cu[i][1]; }
            int mx=cc[0][0],my=cc[0][1];
            for(int i=0;i<7;i++){ if(cc[i][0]<mx)mx=cc[i][0]; if(cc[i][1]<my)my=cc[i][1]; }
            int nrm[7][2];
            for(int i=0;i<7;i++){ nrm[i][0]=cc[i][0]-mx; nrm[i][1]=cc[i][1]-my; }
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
                if(nrm[j][0]<nrm[i][0]||(nrm[j][0]==nrm[i][0]&&nrm[j][1]<nrm[i][1])){
                    int a=nrm[i][0],b=nrm[i][1]; nrm[i][0]=nrm[j][0];nrm[i][1]=nrm[j][1];nrm[j][0]=a;nrm[j][1]=b;}
            }
            int dup=0;
            for(int k=0;k<nseen;k++){ int same=1; for(int i=0;i<7;i++) if(seen[k][i][0]!=nrm[i][0]||seen[k][i][1]!=nrm[i][1]) same=0; if(same){dup=1;break;} }
            if(!dup){ for(int i=0;i<7;i++){seen[nseen][i][0]=nrm[i][0];seen[nseen][i][1]=nrm[i][1];} nseen++; }
        }
    }
    nori=nseen;
    for(int i=0;i<nori;i++)for(int j=0;j<7;j++){ori[i][j][0]=seen[i][j][0];ori[i][j][1]=seen[i][j][1];}
    NP=0;
    for(int o=0;o<nori;o++){
        int w=0,h=0;
        for(int j=0;j<7;j++){ if(ori[o][j][0]+1>w)w=ori[o][j][0]+1; if(ori[o][j][1]+1>h)h=ori[o][j][1]+1; }
        for(int x=0;x+w<=W;x++)for(int y=0;y+h<=H;y++){
            for(int j=0;j<7;j++) pcell[NP][j]=(y+ori[o][j][1])*W+(x+ori[o][j][0]);
            NP++;
        }
    }
    for(int c=0;c<NC;c++) ncpl[c]=0;
    for(int p=0;p<NP;p++)for(int j=0;j<7;j++){ int c=pcell[p][j]; cpl[c][ncpl[c]++]=p; }
}

static void dfs(int cell,int pieces,int freec){
    if(stopped) return;
    nodes++;
    if((nodes&1023)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlimit){stopped=1;return;} }
    if(pieces + freec/7 <= best) return;
    if(cell==NC){ if(pieces>best){ best=pieces; bestn=ncur; memcpy(bestsol,cur,sizeof(int)*ncur);
            fprintf(stderr,"W=%d best=%d\n",W,best);} return; }
    if(occ[cell]){ dfs(cell+1,pieces,freec); return; }
    int *lst=cpl[cell]; int n=ncpl[cell];
    for(int j=0;j<n;j++){
        int p=lst[j]; int ok=1;
        for(int t=0;t<7;t++) if(occ[pcell[p][t]]){ok=0;break;}
        if(!ok) continue;
        for(int t=0;t<7;t++) occ[pcell[p][t]]=1;
        cur[ncur++]=p;
        dfs(cell+1,pieces+1,freec-7);
        ncur--;
        for(int t=0;t<7;t++) occ[pcell[p][t]]=0;
        if(stopped) return;
    }
    occ[cell]=-1;
    dfs(cell+1,pieces,freec-1);
    occ[cell]=0;
}

int main(int argc,char**argv){
    int w=atoi(argv[1]); int h=atoi(argv[2]); tlimit=atof(argv[3]);
    W=w;H=h;NC=w*h; best=0; ncur=0; bestn=0;
    build();
    t0=clock();
    memset(occ,0,sizeof occ);
    dfs(0,0,NC);
    printf("W=%d H=%d best=%d nodes=%ld\n",w,h,best,nodes);
    for(int i=0;i<bestn;i++){
        int p=bestsol[i];
        for(int j=0;j<7;j++){ int c=pcell[p][j]; printf("%d %d ",c%W,c/W); }
        printf("\n");
    }
    return 0;
}
