#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int W,H,N;
static unsigned char occ[4096];
static int shapes[8][7][2]; static int ns;
static int cur[400][7], curCnt, maxD;
static long long nodes, nodeLimit;
static int found;

static void genshapes(void){
    int base[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int seen[8][7][2]; int nseen=0;
    for(int refl=0;refl<2;refl++)for(int rot=0;rot<4;rot++){
        int p[7][2];
        for(int i=0;i<7;i++){
            int x=base[i][0], y=base[i][1];
            if(refl) x=-x;
            for(int r=0;r<rot;r++){ int nx=y, ny=-x; x=nx; y=ny; }
            p[i][0]=x; p[i][1]=y;
        }
        int mx=1000,my=1000;
        for(int i=0;i<7;i++){ if(p[i][0]<mx)mx=p[i][0]; if(p[i][1]<my)my=p[i][1]; }
        for(int i=0;i<7;i++){ p[i][0]-=mx; p[i][1]-=my; }
        for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
            if(p[j][0]<p[i][0]||(p[j][0]==p[i][0]&&p[j][1]<p[i][1])){
                int t=p[i][0];p[i][0]=p[j][0];p[j][0]=t; t=p[i][1];p[i][1]=p[j][1];p[j][1]=t; }
        int dup=0;
        for(int k=0;k<nseen;k++){ int same=1;
            for(int i=0;i<7;i++) if(seen[k][i][0]!=p[i][0]||seen[k][i][1]!=p[i][1]){same=0;break;}
            if(same){dup=1;break;} }
        if(!dup){ for(int i=0;i<7;i++){seen[nseen][i][0]=p[i][0];seen[nseen][i][1]=p[i][1];} nseen++; }
    }
    ns=nseen;
    for(int k=0;k<ns;k++)for(int i=0;i<7;i++){shapes[k][i][0]=seen[k][i][0];shapes[k][i][1]=seen[k][i][1];}
}

/* torus placement enumeration: for cell c=(x,y), shape s, anchor i -> 7 cell indices */
static int mk(int c,int s,int ai,int out[7]){
    int x=c%W, y=c/W;
    int ax=shapes[s][ai][0], ay=shapes[s][ai][1];
    for(int j=0;j<7;j++){
        int nx=((x+shapes[s][j][0]-ax)%W+W)%W;
        int ny=((y+shapes[s][j][1]-ay)%H+H)%H;
        out[j]=ny*W+nx;
    }
    for(int a=0;a<7;a++)for(int b=a+1;b<7;b++) if(out[a]==out[b]) return 0;
    return 1;
}

static int dfs(int pos){
    if(found) return 1;
    if(++nodes>nodeLimit) return 0;
    while(pos<N && occ[pos]) pos++;
    if(pos>=N) return found=1;
    int t[7];
    for(int s=0;s<ns;s++)for(int ai=0;ai<7;ai++){
        if(!mk(pos,s,ai,t)) continue;
        int ok=1;
        for(int j=0;j<7;j++) if(occ[t[j]]){ok=0;break;}
        if(!ok) continue;
        for(int j=0;j<7;j++) occ[t[j]]=1;
        for(int j=0;j<7;j++) cur[curCnt][j]=t[j];
        curCnt++; if(curCnt>maxD)maxD=curCnt;
        if(dfs(pos+1)) return 1;
        curCnt--;
        for(int j=0;j<7;j++) occ[t[j]]=0;
        if(nodes>nodeLimit) return 0;
    }
    return 0;
}

int main(int argc,char**argv){
    genshapes();
    int lo=atoi(argv[1]), hi=atoi(argv[2]);
    nodeLimit = argc>3?atoll(argv[3]):2000000;
    for(W=lo;W<=hi;W++)for(H=W;H<=hi;H++){
        if((W*H)%7) continue;
        N=W*H; if(N>4000) continue;
        memset(occ,0,N); curCnt=0; maxD=0; nodes=0; found=0;
        dfs(0);
        printf("%dx%d: %s (nodes=%lld maxD=%d)\n",W,H,found?"TILED":"no",nodes,maxD);
        fflush(stdout);
        if(found){
            FILE*f=fopen("torus_sol.txt","w");
            fprintf(f,"# %dx%d\n",W,H);
            for(int i=0;i<curCnt;i++){ for(int j=0;j<7;j++) fprintf(f,"%d %d ",cur[i][j]%W,cur[i][j]/W); fprintf(f,"\n"); }
            fclose(f);
            return 0;
        }
    }
    return 0;
}
