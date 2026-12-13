#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int W,H,N;
static unsigned char occ[64*64];
static int shapes[8][7][2]; static int ns;
static int plist[64*64][8][7]; static int npl[64*64];
static int totalCells, covered;
static int holesLeft, holesMax;
static long long nodes, nodeLimit;
static int curSol[400][7], curCnt;
static int bestSol[400][7], bestCnt;
static int found;
static unsigned long long rngstate;
static int shuffleOn;

static unsigned long long rnd(){ rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17; return rngstate; }

static void genshapes(void){
    int base[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int seen[8][7][2]; int nseen=0;
    for(int refl=0;refl<2;refl++){
        for(int rot=0;rot<4;rot++){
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
            // sort
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
                if(p[j][0]<p[i][0]||(p[j][0]==p[i][0]&&p[j][1]<p[i][1])){
                    int t=p[i][0];p[i][0]=p[j][0];p[j][0]=t;
                    t=p[i][1];p[i][1]=p[j][1];p[j][1]=t;
                }
            }
            int dup=0;
            for(int k=0;k<nseen;k++){
                int same=1;
                for(int i=0;i<7;i++) if(seen[k][i][0]!=p[i][0]||seen[k][i][1]!=p[i][1]) {same=0;break;}
                if(same){dup=1;break;}
            }
            if(!dup){
                for(int i=0;i<7;i++){ seen[nseen][i][0]=p[i][0]; seen[nseen][i][1]=p[i][1]; }
                nseen++;
            }
        }
    }
    ns=nseen;
    for(int k=0;k<ns;k++)for(int i=0;i<7;i++){ shapes[k][i][0]=seen[k][i][0]; shapes[k][i][1]=seen[k][i][1]; }
}

static void buildplacements(void){
    for(int y=0;y<H;y++)for(int x=0;x<W;x++){
        int c=y*W+x; npl[c]=0;
        for(int k=0;k<ns;k++){
            int ok=1;
            for(int i=0;i<7;i++){
                int nx=x+shapes[k][i][0], ny=y+shapes[k][i][1];
                if(nx<0||nx>=W||ny<0||ny>=H){ok=0;break;}
            }
            if(!ok) continue;
            // the min cell of this placement must be c: shapes normalized min at (0,0) so yes
            for(int i=0;i<7;i++) plist[c][npl[c]][i]=(y+shapes[k][i][1])*W + (x+shapes[k][i][0]);
            npl[c]++;
        }
    }
}

static void record(void){
    if(curCnt>bestCnt){
        bestCnt=curCnt;
        memcpy(bestSol,curSol,sizeof(int)*7*bestCnt);
    }
}

static int dfs(int pos){
    if(found) return 1;
    if(++nodes>nodeLimit) return 0;
    while(pos<N && occ[pos]) pos++;
    if(pos>=N){
        record();
        if(curCnt>= (N - 0)/7 ){ /* full */ }
        found=1; return 1;
    }
    int empties = N - covered;
    if(empties > holesLeft + 7*((N)/7)) return 0;
    // necessary: empties = 7*future + holesLeft  -> (empties-holesLeft)%7==0
    if(((empties-holesLeft)%7)!=0) return 0;
    if(empties < holesLeft) return 0;
    int c=pos;
    int n=npl[c];
    int order[8];
    for(int i=0;i<n;i++) order[i]=i;
    if(shuffleOn){ for(int i=n-1;i>0;i--){ int j=(int)(rnd()%(unsigned)(i+1)); int t=order[i];order[i]=order[j];order[j]=t; } }
    int tryHoleFirst = shuffleOn ? ((rnd()%100) < 5 && holesLeft>0) : 0;
    if(tryHoleFirst){
        occ[c]=2; covered+=0; holesLeft--; int r=dfs(pos+1); holesLeft++; occ[c]=0;
        if(found) return 1;
    }
    for(int oi=0;oi<n;oi++){
        int k=order[oi];
        int ok=1;
        for(int i=0;i<7;i++) if(occ[plist[c][k][i]]){ok=0;break;}
        if(!ok) continue;
        for(int i=0;i<7;i++) occ[plist[c][k][i]]=1;
        covered+=7;
        for(int i=0;i<7;i++) curSol[curCnt][i]=plist[c][k][i];
        curCnt++;
        if(dfs(pos+1)) return 1;
        curCnt--;
        covered-=7;
        for(int i=0;i<7;i++) occ[plist[c][k][i]]=0;
        if(nodes>nodeLimit) return 0;
    }
    if(!tryHoleFirst && holesLeft>0){
        occ[c]=2; holesLeft--; int r=dfs(pos+1); holesLeft++; occ[c]=0;
        if(found) return 1;
    }
    return 0;
}

int main(int argc,char**argv){
    W=atoi(argv[1]); H=atoi(argv[2]);
    holesMax=atoi(argv[3]); nodeLimit=atoll(argv[4]);
    rngstate = argc>5? strtoull(argv[5],0,10) : 12345ULL;
    shuffleOn = argc>6? atoi(argv[6]) : 0;
    N=W*H; totalCells=N; covered=0; holesLeft=holesMax; nodes=0; curCnt=0; bestCnt=0; found=0;
    genshapes(); buildplacements();
    for(int i=0;i<10;i++) fprintf(stderr,"npl[%d]=%d\n",i,npl[i]); for(int k=0;k<ns;k++){fprintf(stderr,"shape %d:",k); for(int i=0;i<7;i++)fprintf(stderr," (%d,%d)",shapes[k][i][0],shapes[k][i][1]); fprintf(stderr,"\n");} int r=dfs(0);
    fprintf(stderr,"shapes=%d nodes=%lld found=%d best=%d holesUsed=%d\n",ns,nodes,found,bestCnt,holesMax-holesLeft);
    if(found){
        for(int i=0;i<bestCnt;i++){
            for(int j=0;j<7;j++){ int c=bestSol[i][j]; printf("%d %d ", c%W, c/W); }
            printf("\n");
        }
    }
    return 0;
}
