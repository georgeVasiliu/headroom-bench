#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int W,H,K;
static uint64_t avail0[64];
static int px[7]={0,0,0,0,1,2,2}, py[7]={0,1,2,3,1,0,1};

typedef struct { int n; int r[7]; uint64_t b[7]; } Pl;
static Pl *pls; static int npls, cappls;
static int *cstart, *clist;
static long long nodes=0;
static double tlimit=1e9;
static struct timespec t0;
static int found=0;
static int sol[400]; static int soldepth=0;
static int holes_used=0; static int holecells[8];

static double elapsed(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return (t.tv_sec-t0.tv_sec)+1e-9*(t.tv_nsec-t0.tv_nsec);}

static void addpl(int cellsx[7], int cellsy[7]){
    if(npls==cappls){cappls=cappls?cappls*2:1024; pls=realloc(pls,sizeof(Pl)*cappls);}
    Pl*p=&pls[npls];
    // sort cells by index
    int idx[7];
    for(int i=0;i<7;i++) idx[i]=cellsy[i]*W+cellsx[i];
    for(int i=1;i<7;i++){int v=idx[i],x=cellsx[i],y=cellsy[i],j=i-1;while(j>=0&&idx[j]>v){idx[j+1]=idx[j];cellsx[j+1]=cellsx[j];cellsy[j+1]=cellsy[j];j--;}idx[j+1]=v;cellsx[j+1]=x;cellsy[j+1]=y;}
    p->n=7;
    for(int i=0;i<7;i++){p->r[i]=cellsy[i];p->b[i]=1ULL<<cellsx[i];}
    npls++;
}

static void genpls(){
    int shapes[8][7][2]; int ns=0;
    int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=px[i];cur[i][1]=py[i];}
    for(int t=0;t<4;t++){
        for(int refl=0;refl<2;refl++){
            int s[7][2];
            for(int i=0;i<7;i++){ s[i][0]=cur[i][0]; s[i][1]=refl?-cur[i][1]:cur[i][1]; }
            int mnx=999,mny=999;
            for(int i=0;i<7;i++){if(s[i][0]<mnx)mnx=s[i][0];if(s[i][1]<mny)mny=s[i][1];}
            for(int i=0;i<7;i++){s[i][0]-=mnx;s[i][1]-=mny;}
            // dedupe
            int ok=1;
            for(int q=0;q<ns;q++){ int same=1; for(int i=0;i<7;i++){int f=0;for(int j=0;j<7;j++)if(shapes[q][j][0]==s[i][0]&&shapes[q][j][1]==s[i][1]){f=1;break;} if(!f){same=0;break;}} if(same){ok=0;break;} }
            if(ok){ for(int i=0;i<7;i++){shapes[ns][i][0]=s[i][0];shapes[ns][i][1]=s[i][1];} ns++; }
        }
        // rotate cur
        int nc[7][2];
        for(int i=0;i<7;i++){nc[i][0]=cur[i][1];nc[i][1]=-cur[i][0];}
        memcpy(cur,nc,sizeof(cur));
    }
    fprintf(stderr,"orientations: %d\n",ns);
    npls=0;
    for(int s=0;s<ns;s++){
        int mx=0,my=0; for(int i=0;i<7;i++){if(shapes[s][i][0]>mx)mx=shapes[s][i][0];if(shapes[s][i][1]>my)my=shapes[s][i][1];}
        for(int dy=0;dy+my<H;dy++)for(int dx=0;dx+mx<W;dx++){
            int cx[7],cy[7];
            for(int i=0;i<7;i++){cx[i]=shapes[s][i][0]+dx;cy[i]=shapes[s][i][1]+dy;}
            addpl(cx,cy);
        }
    }
    fprintf(stderr,"placements: %d\n",npls);
    // CSR
    cstart=calloc(W*H+1,sizeof(int));
    clist=malloc(sizeof(int)*npls*7);
    for(int p=0;p<npls;p++) for(int i=0;i<7;i++) cstart[pls[p].r[i]*W + __builtin_ctzll(pls[p].b[i]) +1]++;
    for(int i=0;i<W*H;i++) cstart[i+1]+=cstart[i];
    int *fill=calloc(W*H,sizeof(int));
    for(int p=0;p<npls;p++) for(int i=0;i<7;i++){int c=pls[p].r[i]*W+__builtin_ctzll(pls[p].b[i]); clist[cstart[c]+fill[c]++]=p;}
    free(fill);
}

static uint64_t av[64];
static int regions_ok(int holesLeft){
    uint64_t rem[64]; memcpy(rem,av,sizeof(uint64_t)*H);
    int need=0;
    for(int r=0;r<H;r++){
        while(rem[r]){
            int b=__builtin_ctzll(rem[r]);
            uint64_t cur[64]; memset(cur,0,sizeof(uint64_t)*H);
            cur[r]=1ULL<<b; rem[r]&=~(1ULL<<b);
            int size=1; int active=1;
            while(active){
                active=0;
                for(int y=0;y<H;y++){
                    uint64_t n=cur[y];
                    if(y>0)n|=cur[y-1];
                    if(y<H-1)n|=cur[y+1];
                    n|=(cur[y]<<1)|(cur[y]>>1);
                    n&=rem[y];
                    if(n){ size+=__builtin_popcountll(n); rem[y]&=~n; cur[y]|=n; active=1; }
                }
            }
            need += size%7;
            if(need>holesLeft) return 0;
        }
    }
    return 1;
}

static int dfs(int holesLeft,int depth){
    nodes++;
    if((nodes&1023)==0 && elapsed()>tlimit) return -1;
    // find lowest empty cell
    int r=-1; uint64_t m=0;
    for(int y=0;y<H;y++) if(av[y]){ r=y; m=av[y]&-av[y]; break; }
    if(r<0){ found=1; soldepth=depth; return 1; }
    int c=__builtin_ctzll(m);
    int cell=r*W+c;
    // try placements
    for(int k=cstart[cell];k<cstart[cell+1];k++){
        int p=clist[k]; Pl*P=&pls[p];
        int ok=1;
        for(int i=0;i<7;i++) if(!(av[P->r[i]]&P->b[i])){ok=0;break;}
        if(!ok) continue;
        for(int i=0;i<7;i++) av[P->r[i]]&=~P->b[i];
        sol[depth]=p;
        int res;
        if(regions_ok(holesLeft)) res=dfs(holesLeft,depth+1); else res=0;
        for(int i=0;i<7;i++) av[P->r[i]]|=P->b[i];
        if(res==1) return 1;
        if(res==-1) return -1;
    }
    if(holesLeft>0){
        av[r]&=~m;
        holecells[holes_used++]=cell;
        int res;
        if(regions_ok(holesLeft-1)) res=dfs(holesLeft-1,depth);
        else res=0;
        av[r]|=m;
        holes_used--;
        if(res==1){ return 1; }
        if(res==-1) return -1;
    }
    return 0;
}

int main(int argc,char**argv){
    W=atoi(argv[1]); H=atoi(argv[2]); K=atoi(argv[3]);
    tlimit=argc>4?atof(argv[4]):1e9;
    clock_gettime(CLOCK_MONOTONIC,&t0);
    genpls();
    for(int y=0;y<H;y++) av[y]=(W==64)?~0ULL:((1ULL<<W)-1);
    fprintf(stderr,"cstart[0]=%d cstart[1]=%d npls=%d\n",cstart[0],cstart[1],npls);
    fprintf(stderr,"pls0:"); for(int i=0;i<7;i++) fprintf(stderr," (%d,%d)",__builtin_ctzll(pls[0].b[i]),pls[0].r[i]); fprintf(stderr,"\n");
    fprintf(stderr,"regions_ok(K)=%d\n",regions_ok(K));
    int res=dfs(K,0);
    fprintf(stderr,"nodes=%lld elapsed=%.2f\n",nodes,elapsed());
    if(res==1){
        fprintf(stderr,"FOUND pieces=%d\n",soldepth);
        for(int i=0;i<soldepth;i++){ Pl*P=&pls[sol[i]]; for(int j=0;j<7;j++) printf("%d %d%s",__builtin_ctzll(P->b[j]),P->r[j],j==6?"\n":" "); }
    } else fprintf(stderr,"NOSOL\n");
    return 0;
}
