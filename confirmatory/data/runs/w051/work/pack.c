#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 20000

static int plcells[MAXP][7];
static int npl=0;
static int cellpl[NC][64];
static int cellnpl[NC];

static unsigned char covered[NC];
static int solrows[400][7];
static int nsol=0;
static int bestsol[400][7];
static int bestn=-1;
static int holesleft_init=4;
static int holes[4];
static int nholes=0;
static long long nodes=0;
static long long nodecap=2000000000LL;
static clock_t tstart;
static double tlimit=60.0;
static int found=0;
static unsigned long long rngstate=88172645463325252ULL;
static int placed_count=0;
static int uncovered_count=NC;

static inline unsigned long long xrand(void){
    rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17;
    return rngstate;
}

static int shapes[8][7][2];
static int nshapes=0;

static void norm_shape(int cells[7][2], int out[7][2]){
    int mx=1000,my=1000;
    for(int i=0;i<7;i++){ if(cells[i][0]<mx)mx=cells[i][0]; if(cells[i][1]<my)my=cells[i][1]; }
    for(int i=0;i<7;i++){ out[i][0]=cells[i][0]-mx; out[i][1]=cells[i][1]-my; }
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
        if(out[j][0]<out[i][0] || (out[j][0]==out[i][0] && out[j][1]<out[i][1])){
            int a=out[i][0],b=out[i][1]; out[i][0]=out[j][0]; out[i][1]=out[j][1]; out[j][0]=a; out[j][1]=b;
        }
    }
}
static void build_shapes(void){
    int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cur[7][2]; memcpy(cur,base,sizeof(cur));
    nshapes=0;
    for(int r=0;r<4;r++){
        int tmp[7][2];
        for(int i=0;i<7;i++){ tmp[i][0]=cur[i][1]; tmp[i][1]=-cur[i][0]; }
        memcpy(cur,tmp,sizeof(tmp));
        int cand[2][7][2];
        norm_shape(cur,cand[0]);
        int refl[7][2];
        for(int i=0;i<7;i++){ refl[i][0]=-cur[i][0]; refl[i][1]=cur[i][1]; }
        norm_shape(refl,cand[1]);
        for(int t=0;t<2;t++){
            int dup=0;
            for(int k=0;k<nshapes;k++){ if(memcmp(shapes[k],cand[t],sizeof(cand[t]))==0){dup=1;break;} }
            if(!dup){ memcpy(shapes[nshapes],cand[t],sizeof(cand[t])); nshapes++; }
        }
    }
}

static int search(int start,int hl){
    nodes++;
    if(nodes>nodecap) return 2;
    if((nodes&0x3FFFF)==0){
        if(((double)(clock()-tstart))/CLOCKS_PER_SEC>tlimit) return 3;
    }
    int c=start;
    while(c<NC && covered[c]) c++;
    if(c==NC){
        // solution
        if(placed_count>bestn){
            for(int i=0;i<placed_count;i++) memcpy(bestsol[i],solrows[i],sizeof(solrows[i]));
            bestn=placed_count;
            found=1;
        }
        return 1;
    }
    int uc=uncovered_count;
    if(((uc-hl)&7)!=0 && ((uc-hl)%7)!=0) { }
    // prune: (uc - hl) must be divisible by 7
    if(((uc-hl)%7)!=0) return 0;
    int k=cellnpl[c];
    int *lst=cellpl[c];
    // randomized order
    int ord[64];
    for(int i=0;i<k;i++) ord[i]=i;
    for(int i=k-1;i>0;i--){ int j=(int)(xrand()%(unsigned)(i+1)); int t=ord[i];ord[i]=ord[j];ord[j]=t; }
    for(int oi=0;oi<k;oi++){
        int p=lst[ord[oi]];
        int *cl=plcells[p];
        int ok=1;
        for(int j=0;j<7;j++){ if(covered[cl[j]]){ ok=0; break; } }
        if(!ok) continue;
        for(int j=0;j<7;j++) covered[cl[j]]=1;
        uncovered_count-=7;
        memcpy(solrows[placed_count],cl,sizeof(cl));
        placed_count++;
        int r=search(c+1,hl);
        if(r==1) return 1;
        if(r==2||r==3) return r;
        placed_count--;
        for(int j=0;j<7;j++) covered[cl[j]]=0;
        uncovered_count+=7;
    }
    if(hl>0){
        covered[c]=1; uncovered_count--;
        holes[nholes++]=c;
        int r=search(c+1,hl-1);
        nholes--;
        covered[c]=0; uncovered_count++;
        if(r==1) return 1;
        if(r==2||r==3) return r;
    }
    return 0;
}

int main(int argc,char**argv){
    double tl=argc>1?atof(argv[1]):60.0;
    unsigned long long seed=argc>2?strtoull(argv[2],0,10):12345ULL;
    rngstate=seed*2654435761ULL+88172645463325252ULL;
    if(rngstate==0) rngstate=1;
    tlimit=tl;
    build_shapes();
    npl=0;
    for(int i=0;i<NC;i++) cellnpl[i]=0;
    for(int s=0;s<nshapes;s++){
        int mx=0,my=0;
        for(int i=0;i<7;i++){ if(shapes[s][i][0]>mx)mx=shapes[s][i][0]; if(shapes[s][i][1]>my)my=shapes[s][i][1]; }
        for(int ty=0;ty+my<N;ty++)for(int tx=0;tx+mx<N;tx++){
            for(int i=0;i<7;i++) plcells[npl][i]=(ty+shapes[s][i][1])*N+(tx+shapes[s][i][0]);
            for(int i=0;i<7;i++){
                int c=plcells[npl][i];
                if(cellnpl[c]<64) cellpl[c][cellnpl[c]++]=npl;
            }
            npl++;
        }
    }
    fprintf(stderr,"placements=%d\n",npl);
    memset(covered,0,sizeof(covered));
    uncovered_count=NC;
    placed_count=0;
    nholes=0;
    tstart=clock();
    int r=search(0,4);
    fprintf(stderr,"r=%d nodes=%lld bestn=%d\n",r,nodes,bestn);
    if(bestn>0){
        FILE*f=fopen("/work/sol_h.txt","w");
        for(int i=0;i<bestn;i++){
            for(int j=0;j<7;j++) fprintf(f,"%d %d ",bestsol[i][j]%N,bestsol[i][j]/N);
            fprintf(f,"\n");
        }
        fclose(f);
        printf("SCORE %d\n",bestn);
    } else printf("none\n");
    return 0;
}
