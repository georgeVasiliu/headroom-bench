#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NCELL (N*N)
#define NW ((NCELL+63)/64)
#define MAXP (NCELL/7+1)

typedef struct { int cell[7]; unsigned long long m[NW]; } Pl;
static Pl *pl; static int npl, plcap;
static int *cstart,*clist;
static int cellpiece[NCELL];
static unsigned long long emp[NW];   /* cells currently empty */
static int sol[MAXP], nsol;
static unsigned long long A[NW], occ[NW];
static int stk[MAXP], ssp, bestssp; static int beststk[MAXP];
static long long nodes, nodelimit;
static int P0[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static char outfile[256];
static int bestGlobal=-1;

static int cmp2(const void*a,const void*b){const int*x=a,*y=b;if(x[0]!=y[0])return x[0]-y[0];return x[1]-y[1];}

static void saveFile(void){
    FILE*f=fopen(outfile,"w");
    for(int i=0;i<nsol;i++){
        Pl*p=&pl[sol[i]];
        for(int k=0;k<7;k++) fprintf(f,"%d %d%s",p->cell[k]%N,p->cell[k]/N,k<6?" ":"\n");
    }
    fclose(f);
}

static void addpl(int c[7]){
    if(npl==plcap){plcap=plcap?plcap*2:4096;pl=realloc(pl,sizeof(Pl)*plcap);}
    int t[7]; memcpy(t,c,sizeof t); qsort(t,7,sizeof(int),cmp2);
    for(int k=0;k<7;k++) pl[npl].cell[k]=t[k];
    memset(pl[npl].m,0,sizeof pl[npl].m);
    for(int k=0;k<7;k++){int x=t[k];pl[npl].m[x>>6]|=1ULL<<(x&63);}
    npl++;
}

static void genplaces(void){
    int shapes[8][7][2]; int nsh=0;
    for(int r=0;r<4;r++){
        int base[7][2];
        for(int k=0;k<7;k++){
            int x=P0[k][0],y=P0[k][1];
            for(int t=0;t<r;t++){int nx=y,ny=-x;x=nx;y=ny;}
            base[k][0]=x;base[k][1]=y;
        }
        for(int f=0;f<2;f++){
            int s[7][2];
            for(int k=0;k<7;k++){int x=base[k][0],y=base[k][1]; if(f)x=-x; s[k][0]=x;s[k][1]=y;}
            int mx=1<<30,my=1<<30;
            for(int k=0;k<7;k++){if(s[k][0]<mx)mx=s[k][0];if(s[k][1]<my)my=s[k][1];}
            for(int k=0;k<7;k++){s[k][0]-=mx;s[k][1]-=my;}
            for(int a=0;a<7;a++)for(int b=a+1;b<7;b++) if(s[b][0]<s[a][0]||(s[b][0]==s[a][0]&&s[b][1]<s[a][1])){int t0=s[a][0],t1=s[a][1];s[a][0]=s[b][0];s[a][1]=s[b][1];s[b][0]=t0;s[b][1]=t1;}
            int dup=0;
            for(int q=0;q<nsh;q++){int same=1;for(int k=0;k<7;k++)if(shapes[q][k][0]!=s[k][0]||shapes[q][k][1]!=s[k][1]){same=0;break;}if(same){dup=1;break;}}
            if(!dup){for(int k=0;k<7;k++){shapes[nsh][k][0]=s[k][0];shapes[nsh][k][1]=s[k][1];}nsh++;}
        }
    }
    pl=NULL;npl=0;plcap=0;
    for(int q=0;q<nsh;q++){
        int bw=0,bh=0;
        for(int k=0;k<7;k++){if(shapes[q][k][0]>bw)bw=shapes[q][k][0];if(shapes[q][k][1]>bh)bh=shapes[q][k][1];}
        for(int dy=0;dy+bh<N;dy++)for(int dx=0;dx+bw<N;dx++){
            int c[7];
            for(int k=0;k<7;k++) c[k]=(shapes[q][k][1]+dy)*N+(shapes[q][k][0]+dx);
            addpl(c);
        }
    }
    int *cnt=calloc(NCELL+1,sizeof(int));
    for(int i=0;i<npl;i++)for(int k=0;k<7;k++)cnt[pl[i].cell[k]]++;
    cstart=malloc((NCELL+1)*sizeof(int));
    cstart[0]=0; for(int c=0;c<NCELL;c++)cstart[c+1]=cstart[c]+cnt[c];
    clist=malloc(sizeof(int)*(cstart[NCELL]+1));
    int *pos=malloc(sizeof(int)*(NCELL+1)); memcpy(pos,cstart,(NCELL+1)*sizeof(int));
    for(int i=0;i<npl;i++)for(int k=0;k<7;k++)clist[pos[pl[i].cell[k]]++]=i;
    free(pos);free(cnt);
}

static inline int overlaps(const unsigned long long*m){
    for(int w=0;w<NW;w++) if(occ[w]&m[w]) return 1;
    return 0;
}

static int dfs(void){
    if(++nodes>nodelimit) return -1;
    int c=-1;
    for(int w=0;w<NW;w++){
        if(occ[w]!=~0ULL){
            unsigned long long x=~occ[w];
            c=w*64+__builtin_ctzll(x);
            break;
        }
    }
    if(c<0||c>=NCELL){ if(ssp>bestssp){bestssp=ssp;memcpy(beststk,stk,sizeof(int)*ssp);} return 1; }
    int s=cstart[c], e=cstart[c+1], n=e-s;
    int off=n?(int)(rand()%n):0;
    for(int k=0;k<n;k++){
        int idx=clist[s+(off+k)%n];
        unsigned long long*m=pl[idx].m;
        if(overlaps(m)) continue;
        for(int w=0;w<NW;w++) occ[w]|=m[w];
        stk[ssp++]=idx;
        int r=dfs();
        ssp--;
        for(int w=0;w<NW;w++) occ[w]&=~m[w];
        if(r) return r;
    }
    occ[c>>6]|=1ULL<<(c&63);
    int r=dfs();
    occ[c>>6]&=~(1ULL<<(c&63));
    if(r) return r;
    return 0;
}

static void placePiece(int idx){
    for(int k=0;k<7;k++){int c=pl[idx].cell[k];cellpiece[c]=idx;emp[c>>6]&=~(1ULL<<(c&63));}
    sol[nsol++]=idx;
}
static void removePieceAt(int i){
    int idx=sol[i];
    for(int k=0;k<7;k++){int c=pl[idx].cell[k];cellpiece[c]=-1;emp[c>>6]|=1ULL<<(c&63);}
    sol[i]=sol[--nsol];
}

int main(int argc,char**argv){
    unsigned seed = argc>1?(unsigned)atoi(argv[1]):1;
    double tlimit = argc>2?atof(argv[2]):30.0;
    int winmin = argc>3?atoi(argv[3]):8;
    int winmax = argc>4?atoi(argv[4]):16;
    snprintf(outfile,sizeof outfile,argc>5?argv[5]:"best.txt");
    srand(seed);
    genplaces();
    fprintf(stderr,"placements %d\n",npl);
    for(int c=0;c<NCELL;c++) cellpiece[c]=-1;
    for(int c=0;c<NW*64;c++) if(c<NCELL) emp[c>>6]|=1ULL<<(c&63);
    /* initial greedy fill via dfs over whole board */
    memset(A,0,sizeof A);
    for(int w=0;w<NW;w++) A[w]=emp[w];
    for(int w=0;w<NW;w++) occ[w]=~A[w];
    ssp=0;bestssp=-1;nodes=0;nodelimit=4000000;
    dfs();
    for(int i=0;i<bestssp;i++) placePiece(beststk[i]);
    fprintf(stderr,"init %d\n",nsol);
    bestGlobal=nsol; saveFile();

    clock_t t0=clock();
    long long iter=0;
    while(((double)(clock()-t0)/CLOCKS_PER_SEC)<tlimit){
        iter++;
        int w = winmin + rand()%(winmax-winmin+1);
        int h = winmin + rand()%(winmax-winmin+1);
        if((rand()%20)==0){ w = winmax + rand()%10; h = winmax + rand()%10; }
        if(w>N)w=N; if(h>N)h=N;
        int x0 = rand()%(N-w+1), y0 = rand()%(N-h+1);
        /* remove pieces intersecting window */
        unsigned long long wm[NW]; memset(wm,0,sizeof wm);
        for(int y=y0;y<y0+h;y++) for(int x=x0;x<x0+w;x++){int c=y*N+x; wm[c>>6]|=1ULL<<(c&63);}
        int removed[MAXP], nrem=0;
        for(int i=nsol-1;i>=0;i--){
            Pl*p=&pl[sol[i]]; int hit=0;
            for(int k=0;k<7;k++){int c=p->cell[k]; if(wm[c>>6]>>(c&63)&1ULL){hit=1;break;}}
            if(hit){ removed[nrem++]=sol[i]; removePieceAt(i); }
        }
        /* build A = emp | cells of removed pieces */
        for(int q=0;q<NW;q++) A[q]=emp[q];
        for(int q=0;q<nrem;q++){Pl*p=&pl[removed[q]]; for(int k=0;k<7;k++){int c=p->cell[k]; A[c>>6]|=1ULL<<(c&63);}}
        for(int q=0;q<NW;q++) occ[q]=~A[q];
        ssp=0;bestssp=-1;nodes=0;nodelimit = 1500 + (long long)(rand()%4000);
        dfs();
        int accept = 0;
        if(bestssp>nrem) accept=1;
        else if(bestssp==nrem && (rand()&3)) accept=1;
        if(accept){
            for(int i=0;i<bestssp;i++) placePiece(beststk[i]);
            if(nsol>bestGlobal){bestGlobal=nsol;saveFile();fprintf(stderr,"iter %lld best %d\n",iter,bestGlobal);}
        } else {
            for(int q=0;q<nrem;q++) placePiece(removed[q]);
        }
    }
    fprintf(stderr,"done iters=%lld best=%d time=%.2f\n",iter,bestGlobal,(double)(clock()-t0)/CLOCKS_PER_SEC);
    return 0;
}
