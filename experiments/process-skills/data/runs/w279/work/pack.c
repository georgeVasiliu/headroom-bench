#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int W,H,NCELL,NW;
static unsigned long long *cov;
static int maxholes, holesUsed;
typedef struct { int c[7]; } Pl;
static Pl *pl; static int npl, plcap;
static int *cstart, *clist; /* CSR placements covering cell */

static int *stackpl; static int sp=0, bestsp=-1;
static long long nodes=0, nodelimit=0; static double tlimit=1e9; static clock_t t0;
static char outfile[256];

static int P0[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};

static int cmp2(const void*a,const void*b){const int*x=a,*y=b;if(x[0]!=y[0])return x[0]-y[0];return x[1]-y[1];}

static void save(void){
    FILE*f=fopen(outfile,"w");
    for(int i=0;i<sp;i++){
        Pl*p=&pl[stackpl[i]];
        for(int k=0;k<7;k++) fprintf(f,"%d %d%s",p->c[k]%W,p->c[k]/W,k<6?" ":"\n");
    }
    fclose(f);
}

static void addpl(int c[7]){
    if(npl==plcap){plcap=plcap?plcap*2:1024;pl=realloc(pl,sizeof(Pl)*plcap);}
    int t[7]; memcpy(t,c,sizeof t); qsort(t,7,sizeof(int),cmp2);
    for(int k=0;k<7;k++) pl[npl].c[k]=t[k];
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
            for(int k=0;k<7;k++){
                int x=base[k][0],y=base[k][1];
                if(f) x=-x;
                s[k][0]=x;s[k][1]=y;
            }
            int mx=1<<30,my=1<<30;
            for(int k=0;k<7;k++){if(s[k][0]<mx)mx=s[k][0];if(s[k][1]<my)my=s[k][1];}
            for(int k=0;k<7;k++){s[k][0]-=mx;s[k][1]-=my;}
            for(int a=0;a<7;a++)for(int b=a+1;b<7;b++) if(s[b][0]<s[a][0]||(s[b][0]==s[a][0]&&s[b][1]<s[a][1])){int t0=s[a][0],t1=s[a][1];s[a][0]=s[b][0];s[a][1]=s[b][1];s[b][0]=t0;s[b][1]=t1;}
            int dup=0;
            for(int q=0;q<nsh;q++){int same=1;for(int k=0;k<7;k++)if(shapes[q][k][0]!=s[k][0]||shapes[q][k][1]!=s[k][1]){same=0;break;}if(same){dup=1;break;}}
            if(!dup){for(int k=0;k<7;k++){shapes[nsh][k][0]=s[k][0];shapes[nsh][k][1]=s[k][1];}nsh++;}
        }
    }
    fprintf(stderr,"orientations: %d\n",nsh);
    pl=NULL;npl=0;plcap=0;
    for(int q=0;q<nsh;q++){
        int bw=0,bh=0;
        for(int k=0;k<7;k++){if(shapes[q][k][0]>bw)bw=shapes[q][k][0];if(shapes[q][k][1]>bh)bh=shapes[q][k][1];}
        for(int dy=0;dy+bh<H;dy++)for(int dx=0;dx+bw<W;dx++){
            int c[7];
            for(int k=0;k<7;k++) c[k]=(shapes[q][k][1]+dy)*W+(shapes[q][k][0]+dx);
            addpl(c);
        }
    }
    fprintf(stderr,"placements: %d\n",npl);
    int *cnt=calloc(NCELL+1,sizeof(int));
    for(int i=0;i<npl;i++)for(int k=0;k<7;k++)cnt[pl[i].c[k]]++;
    cstart=malloc((NCELL+1)*sizeof(int));
    cstart[0]=0; for(int c=0;c<NCELL;c++)cstart[c+1]=cstart[c]+cnt[c];
    clist=malloc(sizeof(int)*(cstart[NCELL]+1));
    int *pos=malloc(sizeof(int)*(NCELL+1)); memcpy(pos,cstart,(NCELL+1)*sizeof(int));
    for(int i=0;i<npl;i++)for(int k=0;k<7;k++)clist[pos[pl[i].c[k]]++]=i;
    free(pos);free(cnt);
}

static unsigned long long *pmask; /* per placement bitmask */

static inline int overlap(int idx){
    unsigned long long *m=pmask+idx*NW;
    for(int w=0;w<NW;w++) if(cov[w]&m[w]) return 1;
    return 0;
}
static inline void apply(int idx){
    unsigned long long *m=pmask+idx*NW;
    for(int w=0;w<NW;w++) cov[w]|=m[w];
}
static inline void unapply(int idx){
    unsigned long long *m=pmask+idx*NW;
    for(int w=0;w<NW;w++) cov[w]&=~m[w];
}

static int dfs(void){
    if((++nodes & 511)==0){
        if(nodes>nodelimit) return -1;
        if(((nodes>>9)&7)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) return -1;
    }
    int c=-1;
    for(int w=0;w<NW;w++){
        if(cov[w]!=~0ULL){
            unsigned long long x=~cov[w];
            int b=__builtin_ctzll(x);
            int cc=w*64+b;
            if(cc<NCELL){c=cc;}
            break;
        }
    }
    if(c<0){ if(sp>bestsp){bestsp=sp; save(); fprintf(stderr,"new best %d pieces (holes used %d) nodes %lld\n",bestsp,holesUsed,nodes);} return 1; }
    int s=cstart[c], e=cstart[c+1], n=e-s;
    int off = n? (int)(rand()%n):0;
    for(int k=0;k<n;k++){
        int idx=clist[s+(off+k)%n];
        if(overlap(idx)) continue;
        apply(idx); stackpl[sp++]=idx;
        int r=dfs();
        sp--; unapply(idx);
        if(r) return r;
    }
    if(holesUsed<maxholes){
        holesUsed++;
        cov[c>>6]|=1ULL<<(c&63);
        int r=dfs();
        cov[c>>6]&=~(1ULL<<(c&63));
        holesUsed--;
        if(r) return r;
    }
    return 0;
}

int main(int argc,char**argv){
    if(argc<6){fprintf(stderr,"usage: pack W H maxholes nodelimit seed [timelimit] [out]\n");return 1;}
    W=atoi(argv[1]);H=atoi(argv[2]);maxholes=atoi(argv[3]);nodelimit=atoll(argv[4]);unsigned seed=atoi(argv[5]);
    tlimit = argc>6? atof(argv[6]) : 1e9;
    NCELL=W*H; NW=(NCELL+63)/64;
    if(argc>7) snprintf(outfile,sizeof outfile,"%s",argv[7]); else snprintf(outfile,sizeof outfile,"best_%dx%d.txt",W,H);
    srand(seed);
    genplaces();
    pmask=calloc((size_t)npl*NW,sizeof(unsigned long long));
    for(int i=0;i<npl;i++)for(int k=0;k<7;k++){int c=pl[i].c[k];pmask[(size_t)i*NW+(c>>6)]|=1ULL<<(c&63);}
    cov=calloc(NW,sizeof(unsigned long long));
    for(int c=NCELL;c<NW*64;c++) cov[c>>6]|=1ULL<<(c&63);
    stackpl=malloc(sizeof(int)*(NCELL+1));
    t0=clock();
    int r=dfs();
    fprintf(stderr,"done r=%d best=%d nodes=%lld time=%.2f\n",r,bestsp,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);
    return 0;
}
