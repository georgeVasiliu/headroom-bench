#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define N 47
#define NC (N*N)
#define MAXP 30000
#define MAXCAND 400000
static int basep[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int nshapes=0; int shp[8][7][2];
int np=0; int pcells[MAXP][7]; int prow[MAXP]; uint64_t pmask[MAXP][4];
int candStart[NC+1]; int candList[MAXCAND];
uint64_t rows[N]; uint64_t FULL;
unsigned long long rng=88172645463325252ULL;
static inline unsigned long long xrand(void){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return rng;}
void genShapes(void){
    int cur[7][2]; memcpy(cur,basep,sizeof(basep));
    int seen[8][7][2]; int ns=0;
    for(int r=0;r<4;r++){
        int nx[7][2]; for(int i=0;i<7;i++){ nx[i][0]=cur[i][1]; nx[i][1]=-cur[i][0]; }
        memcpy(cur,nx,sizeof(nx));
        for(int m=0;m<2;m++){
            int s[7][2]; for(int i=0;i<7;i++){ s[i][0]= m? -cur[i][0]:cur[i][0]; s[i][1]=cur[i][1]; }
            int mx=100,my=100; for(int i=0;i<7;i++){ if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1]; }
            for(int i=0;i<7;i++){ s[i][0]-=mx; s[i][1]-=my; }
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(s[j][0]<s[i][0]||(s[j][0]==s[i][0]&&s[j][1]<s[i][1])){int t0=s[i][0],t1=s[i][1];s[i][0]=s[j][0];s[i][1]=s[j][1];s[j][0]=t0;s[j][1]=t1;}
            int dup=0; for(int k=0;k<ns;k++){ int same=1; for(int i=0;i<7;i++) if(seen[k][i][0]!=s[i][0]||seen[k][i][1]!=s[i][1]){same=0;break;} if(same){dup=1;break;} }
            if(!dup){ for(int i=0;i<7;i++){seen[ns][i][0]=s[i][0];seen[ns][i][1]=s[i][1];} ns++; }
        }
    }
    nshapes=ns; for(int k=0;k<ns;k++)for(int i=0;i<7;i++){shp[k][i][0]=seen[k][i][0];shp[k][i][1]=seen[k][i][1];}
}
void genPlacements(void){
    np=0;
    for(int k=0;k<nshapes;k++){
        int w=0,h=0; for(int i=0;i<7;i++){ if(shp[k][i][0]>w)w=shp[k][i][0]; if(shp[k][i][1]>h)h=shp[k][i][1]; }
        w++;h++;
        for(int dy=0;dy+h<=N;dy++)for(int dx=0;dx+w<=N;dx++){
            int mnr=100;
            for(int i=0;i<7;i++){int x=dx+shp[k][i][0], y=dy+shp[k][i][1]; pcells[np][i]=y*N+x; if(y<mnr)mnr=y;}
            prow[np]=mnr;
            for(int t=0;t<4;t++)pmask[np][t]=0;
            for(int i=0;i<7;i++){int x=dx+shp[k][i][0], y=dy+shp[k][i][1]; pmask[np][y-mnr]|=(1ULL<<x);}
            np++;
        }
    }
}
void buildCand(void){
    int c2[NC]; memset(c2,0,sizeof(c2));
    for(int p=0;p<np;p++)for(int i=0;i<7;i++)c2[pcells[p][i]]++;
    int s=0; for(int c=0;c<NC;c++){candStart[c]=s; s+=c2[c];}
    candStart[NC]=s;
    int pos[NC]; memcpy(pos,candStart,sizeof(pos));
    for(int p=0;p<np;p++)for(int i=0;i<7;i++){int c=pcells[p][i]; candList[pos[c]++]=p;}
}
static inline int isValid(int q){
    int r=prow[q];
    if(rows[r]&pmask[q][0])return 0;
    if(pmask[q][1]&&(rows[r+1]&pmask[q][1]))return 0;
    if(pmask[q][2]&&(rows[r+2]&pmask[q][2]))return 0;
    if(pmask[q][3]&&(rows[r+3]&pmask[q][3]))return 0;
    return 1;
}
static inline void placeP(int p){ int r=prow[p]; rows[r]|=pmask[p][0]; rows[r+1]|=pmask[p][1]; rows[r+2]|=pmask[p][2]; rows[r+3]|=pmask[p][3]; }
int cur[400]; int ncur;
int best[400]; int nbest;
int buf[2000];
int main(int argc,char**argv){
    int iters=argc>1?atoi(argv[1]):1000;
    unsigned long long seed=argc>2?strtoull(argv[2],0,10):1;
    rng=seed*2654435761ULL+12345;
    FULL=(1ULL<<N)-1;
    genShapes(); genPlacements(); buildCand();
    nbest=0;
    for(int it=0;it<iters;it++){
        memset(rows,0,sizeof(rows)); ncur=0;
        for(int y=0;y<N;y++)for(int x=0;x<N;x++){
            int c=y*N+x;
            if((rows[y]>>x)&1) continue;
            int s=candStart[c],e=candStart[c+1],nv=0;
            for(int i=s;i<e;i++){int q=candList[i]; if(isValid(q))buf[nv++]=q;}
            if(!nv)continue;
            int pick=buf[xrand()%nv];
            placeP(pick); cur[ncur++]=pick;
        }
        if(ncur>nbest){ nbest=ncur; memcpy(best,cur,sizeof(int)*ncur); }
        if(it%100==0||it<5)fprintf(stderr,"it %d cur %d best %d\n",it,ncur,nbest);
    }
    printf("BEST %d\n",nbest);
    FILE*f=fopen("greedy_sol.txt","w");
    for(int i=0;i<nbest;i++){int p=best[i];for(int j=0;j<7;j++){int c=pcells[p][j];fprintf(f,"%d %d",c%N,c/N); if(j<6)fprintf(f," ");}fprintf(f,"\n");}
    fclose(f);
    return 0;
}
