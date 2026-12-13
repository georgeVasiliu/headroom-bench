#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};
int shapes[8][7][2]; int nshapes=0;
int pl[20000][7]; int npl=0;
int cellpl[NC][64]; int cellcnt[NC];
unsigned char occ[NC];
int cur[400]; int ncur;
long nodes, nodeLimit;
int bestpieces; int bestsol[400];
int order[NC][64];
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
int nodeLimitHit;

void addshape(int pts[7][2]){
    int mx=99,my=99;
    for(int i=0;i<7;i++){ if(pts[i][0]<mx)mx=pts[i][0]; if(pts[i][1]<my)my=pts[i][1];}
    for(int i=0;i<7;i++){ shapes[nshapes][i][0]=pts[i][0]-mx; shapes[nshapes][i][1]=pts[i][1]-my; }
    nshapes++;
}
int hasShape(int pts[7][2]){
    int mx=99,my=99;
    for(int i=0;i<7;i++){ if(pts[i][0]<mx)mx=pts[i][0]; if(pts[i][1]<my)my=pts[i][1];}
    for(int s=0;s<nshapes;s++){
        int cnt=0;
        for(int i=0;i<7;i++) for(int j=0;j<7;j++)
            if(shapes[s][j][0]==pts[i][0]-mx && shapes[s][j][1]==pts[i][1]-my) cnt++;
        if(cnt==7) return 1;
    }
    return 0;
}
void build(){
    int cur7[7][2];
    for(int i=0;i<7;i++){cur7[i][0]=PX[i];cur7[i][1]=PY[i];}
    for(int r=0;r<4;r++){
        int t[7][2];
        for(int i=0;i<7;i++){t[i][0]=cur7[i][1];t[i][1]=-cur7[i][0];}
        for(int i=0;i<7;i++){cur7[i][0]=t[i][0];cur7[i][1]=t[i][1];}
        if(!hasShape(cur7)) addshape(cur7);
        int m[7][2];
        for(int i=0;i<7;i++){m[i][0]=-cur7[i][0];m[i][1]=cur7[i][1];}
        if(!hasShape(m)) addshape(m);
    }
    for(int s=0;s<nshapes;s++){
        int w=0,h=0;
        for(int i=0;i<7;i++){ if(shapes[s][i][0]>w)w=shapes[s][i][0]; if(shapes[s][i][1]>h)h=shapes[s][i][1]; }
        for(int dx=0;dx+w<N;dx++) for(int dy=0;dy+h<N;dy++){
            for(int i=0;i<7;i++) pl[npl][i]=(shapes[s][i][1]+dy)*N+(shapes[s][i][0]+dx);
            npl++;
        }
    }
    for(int i=0;i<NC;i++) cellcnt[i]=0;
    for(int k=0;k<npl;k++) for(int i=0;i<7;i++){ int c=pl[k][i]; cellpl[c][cellcnt[c]++]=k; }
}
void shuffleOrder(){
    for(int c=0;c<NC;c++){
        int n=cellcnt[c];
        for(int i=0;i<n;i++) order[c][i]=cellpl[c][i];
        for(int i=n-1;i>0;i--){ int j=xr()%(i+1); int t=order[c][i]; order[c][i]=order[c][j]; order[c][j]=t; }
    }
}
void saveSol(int n){
    FILE*f=fopen("best.txt","w");
    for(int i=0;i<n;i++){
        int k=bestsol[i];
        for(int j=0;j<7;j++) fprintf(f,"%d %d ", pl[k][j]%N, pl[k][j]/N);
        fprintf(f,"\n");
    }
    fclose(f);
}
void dfs(int freecells, int pieces){
    if(pieces + freecells/7 <= bestpieces) return;
    if(++nodes > nodeLimit){ nodeLimitHit=1; return; }
    int p=-1;
    for(int i=0;i<NC;i++) if(occ[i]==0){p=i;break;}
    if(p<0){
        if(pieces>bestpieces){ bestpieces=pieces; memcpy(bestsol,cur,sizeof(int)*ncur); saveSol(pieces);
            fprintf(stderr,"  new best %d\n",pieces); }
        return;
    }
    int n=cellcnt[p];
    for(int oi=0;oi<n;oi++){
        int k=order[p][oi];
        int ok=1;
        for(int j=0;j<7;j++) if(occ[pl[k][j]]){ok=0;break;}
        if(!ok) continue;
        for(int j=0;j<7;j++) occ[pl[k][j]]=1;
        cur[ncur++]=k;
        dfs(freecells-7,pieces+1);
        ncur--;
        for(int j=0;j<7;j++) occ[pl[k][j]]=0;
        if(nodeLimitHit) return;
    }
    occ[p]=2;
    dfs(freecells-1,pieces);
    occ[p]=0;
}
int main(int argc,char**argv){
    long timelimit = argc>1?atol(argv[1]):30;
    nodeLimit = argc>2?atol(argv[2]):3000000LL;
    long seed = argc>3?atol(argv[3]):1;
    build();
    rngstate ^= seed*2654435761ULL;
    bestpieces=0;
    time_t start=time(NULL);
    int iter=0;
    while(time(NULL)-start < timelimit){
        memset(occ,0,sizeof(occ)); ncur=0; nodes=0; nodeLimitHit=0;
        shuffleOrder();
        dfs(NC,0);
        iter++;
        fprintf(stderr,"iter %d best=%d nodes=%ld\n",iter,bestpieces,nodes);
    }
    printf("best=%d iters=%d\n",bestpieces,iter);
    return 0;
}
