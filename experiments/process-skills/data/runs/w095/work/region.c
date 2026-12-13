// region repacker: remove pieces intersecting a box, then exactly repack the freed cells
// usage: region <solfile> <x0> <y0> <x1> <y1> <outfile> <timelimit> <seed>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define B 47
#define NC (B*B)
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int ori[8][7][2]; static int no=0;

#define MAXP 20000
#define MAXNODES (MAXP*8+NC+16)
static int L[MAXNODES],R[MAXNODES],U[MAXNODES],D[MAXNODES],COL[MAXNODES],ROW[MAXNODES];
static int S[NC+1];
static int sz=0;
static int plc[MAXP][7]; static int npl=0;
static int rowplc[MAXP]; // row -> index into plc
static int *solrows; static int nsol=0;
static long long nodes=0,nodelimit=0;
static int budget_left=0; static int found=0;
static uint64_t rngstate=12345;
static inline uint64_t xr(){ uint64_t x=rngstate; x^=x<<13; x^=x>>7; x^=x<<17; rngstate=x; return x;}
static inline int rnd(int n){ return (int)(xr()%(uint64_t)n); }

static void init_cols(int n){
    for(int i=0;i<=n;i++){ int id=sz++; COL[id]=i; L[id]=(i==0?n:i-1); R[id]=(i==n?0:i+1); U[id]=D[id]=id; S[i]=0; }
}
static void add_row(int *cols,int k,int rowid){
    int first=-1,prev=-1;
    for(int j=0;j<k;j++){
        int c=cols[j]; int id=sz++; COL[id]=c; ROW[id]=rowid;
        U[id]=U[c]; D[id]=c; D[U[c]]=id; U[c]=id; S[c]++;
        if(first<0){first=prev=id;} else {R[prev]=id; L[id]=prev; prev=id;}
    }
    R[prev]=first; L[first]=prev;
}
static inline void cover(int c){
    R[L[c]]=R[c]; L[R[c]]=L[c];
    for(int i=D[c];i!=c;i=D[i]) for(int j=R[i];j!=i;j=R[j]){ U[D[j]]=U[j]; D[U[j]]=D[j]; S[COL[j]]--; }
}
static inline void uncover(int c){
    for(int i=U[c];i!=c;i=U[i]) for(int j=L[i];j!=i;j=L[j]){ S[COL[j]]++; U[D[j]]=j; D[U[j]]=j; }
    R[L[c]]=c; L[R[c]]=c;
}
static int *rowbuf; static int rowbufcap=4096;
static int solve(){
    if(R[0]==0){ found=1; return 1; }
    if(nodes++>nodelimit) return 0;
    int bestc=-1,bests=1<<30,ties=0;
    for(int c=R[0];c!=0;c=R[c]){
        if(S[c]<bests){bests=S[c];bestc=c;ties=1;}
        else if(S[c]==bests){ties++; if(rnd(ties)==0) bestc=c;}
    }
    if(bests==0){
        if(budget_left>0){ budget_left--; cover(bestc); if(solve()) return 1; uncover(bestc); budget_left++; }
        return 0;
    }
    cover(bestc);
    int cnt=0;
    for(int r=D[bestc];r!=bestc;r=D[r]){ if(cnt>=rowbufcap){ rowbufcap*=2; rowbuf=realloc(rowbuf,sizeof(int)*rowbufcap);} rowbuf[cnt++]=r; }
    for(int i=cnt-1;i>0;i--){ int j=rnd(i+1); int t=rowbuf[i];rowbuf[i]=rowbuf[j];rowbuf[j]=t; }
    for(int k=0;k<cnt;k++){
        int r=rowbuf[k];
        solrows[nsol++]=ROW[r];
        for(int j=R[r];j!=r;j=R[j]) cover(COL[j]);
        if(solve()) return 1;
        for(int j=L[r];j!=r;j=L[j]) uncover(COL[j]);
        nsol--;
    }
    uncover(bestc);
    if(budget_left>0){ budget_left--; cover(bestc); if(solve()) return 1; uncover(bestc); budget_left++; }
    return 0;
}

int main(int argc,char**argv){
    const char*solf=argv[1];
    int x0=atoi(argv[2]),y0=atoi(argv[3]),x1=atoi(argv[4]),y1=atoi(argv[5]);
    const char*outf=argv[6];
    double tl=atof(argv[7]);
    unsigned seed=atoi(argv[8]);
    rngstate=88172645463325252ULL ^ ((uint64_t)seed*0x9E3779B97F4A7C15ULL);
    for(int i=0;i<50;i++) xr();
    rowbuf=malloc(sizeof(int)*rowbufcap);
    // orientations
    int cur[7][2];
    for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
    for(int r=0;r<4;r++){
        int refl[7][2];
        for(int i=0;i<7;i++){refl[i][0]=-cur[i][0];refl[i][1]=cur[i][1];}
        int (*arrs[2])[2]={cur,refl};
        for(int a=0;a<2;a++){
            int mnx=100,mny=100;
            for(int i=0;i<7;i++){if(arrs[a][i][0]<mnx)mnx=arrs[a][i][0];if(arrs[a][i][1]<mny)mny=arrs[a][i][1];}
            int t[7][2]; for(int i=0;i<7;i++){t[i][0]=arrs[a][i][0]-mnx;t[i][1]=arrs[a][i][1]-mny;}
            int dup=0;
            for(int o=0;o<no;o++){int same=1;for(int i=0;i<7;i++){int f=0;for(int j=0;j<7;j++)if(ori[o][j][0]==t[i][0]&&ori[o][j][1]==t[i][1]){f=1;break;}if(!f){same=0;break;}}if(same){dup=1;break;}}
            if(!dup){for(int i=0;i<7;i++){ori[no][i][0]=t[i][0];ori[no][i][1]=t[i][1];}no++;}
        }
        for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}
    }
    // read solution
    static unsigned char occ[NC];
    static int fixedpcs[400][7]; int nfixed=0;
    FILE*f=fopen(solf,"r");
    if(!f){fprintf(stderr,"cannot open sol\n");return 1;}
    char line[4096];
    while(fgets(line,sizeof(line),f)){
        int v[14]; int k=0; char*p=line;
        while(k<14){ while(*p==' ')p++; if(*p=='\n'||*p==0)break; v[k++]=strtol(p,&p,10); }
        if(k<14) continue;
        int cells[7]; int hit=0;
        for(int i=0;i<7;i++){ int x=v[2*i],y=v[2*i+1]; cells[i]=y*B+x; if(x>=x0&&x<=x1&&y>=y0&&y<=y1) hit=1; }
        if(hit) continue;
        for(int i=0;i<7;i++) occ[cells[i]]=1;
        memcpy(fixedpcs[nfixed],cells,sizeof(int)*7); nfixed++;
    }
    fclose(f);
    // free cells
    int nfree=0;
    for(int c=0;c<NC;c++) if(!occ[c]) nfree++;
    // enumerate placements fully inside free cells
    for(int o=0;o<no;o++){
        int mx=0,my=0; for(int i=0;i<7;i++){if(ori[o][i][0]>mx)mx=ori[o][i][0];if(ori[o][i][1]>my)my=ori[o][i][1];}
        for(int dx=0;dx+mx<B;dx++)for(int dy=0;dy+my<B;dy++){
            int ok=1,cells[7];
            for(int i=0;i<7;i++){int x=ori[o][i][0]+dx,y=ori[o][i][1]+dy; int c=y*B+x; if(occ[c]){ok=0;break;} cells[i]=c;}
            if(!ok) continue;
            memcpy(plc[npl],cells,sizeof(int)*7); npl++;
        }
    }
    solrows=malloc(sizeof(int)*(npl+1));
    fprintf(stderr,"nfixed=%d nfree=%d npl=%d\n",nfixed,nfree,npl);
    clock_t t0=clock();
    // NOTE: rebuild matrix once per h
    int nplcount=npl;
    int bestadded=-1; static int bestrows[400]; int nbestadded=0;
    int hstart=nfree%7;
    for(int h=hstart; h<=nfree; h+=7){
        if((double)(clock()-t0)/CLOCKS_PER_SEC>=tl) break;
        sz=0;
        init_cols(NC);
        for(int p=0;p<nplcount;p++){ int cols[7]; for(int i=0;i<7;i++) cols[i]=plc[p][i]+1; add_row(cols,7,p); }
        int attempt=0; int got=0;
        while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
            attempt++;
            nsol=0; budget_left=h; found=0;
            nodelimit=nodes+3000000;
            if(solve()){ got=1; break; }
        }
        if(got){
            int n=nfree-h; // cells covered
            int npieces=n/7;
            fprintf(stderr,"h=%d found %d pieces in region (attempts=%d)\n",h,npieces,attempt);
            if(npieces>bestadded){ bestadded=npieces; nbestadded=nsol; memcpy(bestrows,solrows,sizeof(int)*nsol); }
            break;
        } else fprintf(stderr,"h=%d failed (attempts=%d)\n",h,attempt);
    }
    // write output: fixed pieces + best region pieces
    f=fopen(outf,"w");
    for(int i=0;i<nfixed;i++){ for(int j=0;j<7;j++) fprintf(f,"%d %d ",fixedpcs[i][j]%B,fixedpcs[i][j]/B); fprintf(f,"\n"); }
    for(int i=0;i<nbestadded;i++){ int p=bestrows[i]; for(int j=0;j<7;j++) fprintf(f,"%d %d ",plc[p][j]%B,plc[p][j]/B); fprintf(f,"\n"); }
    fclose(f);
    printf("RESULT total=%d (fixed %d + region %d)\n",nfixed+bestadded,nfixed,bestadded>0?bestadded:0);
    return 0;
}
