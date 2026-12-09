#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define R 31
#define K 16
#define NT 560

static int M[R][K];
static unsigned char cnt[NT][27];
static int tidx[K][K][K];
static int score;
static int tcol[NT][3];

typedef struct { short t; unsigned char p, ca, cb, cc; } Mov;
static Mov moves[K][105];

static unsigned long long rngstate = 88172645463325252ULL;
static inline unsigned long long xr(void){
    rngstate ^= rngstate << 13; rngstate ^= rngstate >> 7; rngstate ^= rngstate << 17;
    return rngstate;
}
static inline double drand(void){ return (double)(xr() >> 11) * (1.0/9007199254740992.0); }

static int wpos[3] = {9,3,1};

static void compute(void){
    int t,r;
    memset(cnt,0,sizeof(cnt));
    score=0;
    for(t=0;t<NT;t++){
        int a=tcol[t][0], b=tcol[t][1], c=tcol[t][2];
        for(r=0;r<R;r++){
            int v = 9*M[r][a]+3*M[r][b]+M[r][c];
            if(cnt[t][v]++ == 0) score++;
        }
    }
}

/* apply flip and return delta */
static inline int doflip(int r,int c,int nb){
    int a = M[r][c];
    int diff = nb - a;
    int delta = 0;
    const Mov *mv = moves[c];
    int q;
    if(diff==0) return 0;
    for(q=0;q<105;q++){
        int t = mv[q].t, p = mv[q].p;
        int va = M[r][mv[q].ca], vb = M[r][mv[q].cb], vc = M[r][mv[q].cc];
        int old = 9*va+3*vb+vc;
        int nw = old + diff*wpos[p];
        if(--cnt[t][old]==0) delta--;
        if(cnt[t][nw]++==0) delta++;
    }
    M[r][c]=nb;
    score += delta;
    return delta;
}

static void init_moves(void){
    int i,j,l,t=0;
    for(i=0;i<K;i++)for(j=i+1;j<K;j++)for(l=j+1;l<K;l++){
        tidx[i][j][l]=t; tcol[t][0]=i; tcol[t][1]=j; tcol[t][2]=l; t++;
    }
    for(int c=0;c<K;c++){
        int q=0;
        for(i=0;i<K;i++)for(j=i+1;j<K;j++)for(l=j+1;l<K;l++){
            if(i==c||j==c||l==c){
                moves[c][q].t=tidx[i][j][l];
                moves[c][q].ca=i; moves[c][q].cb=j; moves[c][q].cc=l;
                moves[c][q].p = (i==c)?0:((j==c)?1:2);
                q++;
            }
        }
        if(q!=105){fprintf(stderr,"bad q %d\n",q);exit(1);}
    }
}

static int bestM[R][K];
static int bestscore;

static void save(const char*path){
    FILE*f=fopen(path,"w");
    for(int r=0;r<R;r++){
        for(int c=0;c<K;c++){ fprintf(f,"%d",bestM[r][c]); if(c<K-1) fprintf(f," "); }
        fprintf(f,"\n");
    }
    fclose(f);
}

int main(int argc,char**argv){
    long long iters = atoll(argv[1]);
    double T0 = atof(argv[2]);
    double T1 = atof(argv[3]);
    rngstate ^= (unsigned long long)atoll(argv[4])*0x9E3779B97F4A7C15ULL + 12345;
    for(int i=0;i<50;i++) xr();
    const char*out = argv[5];
    init_moves();
    for(int r=0;r<R;r++)for(int c=0;c<K;c++) M[r][c] = (int)(xr()%3);
    compute();
    bestscore=score; memcpy(bestM,M,sizeof(M));
    double T=T0;
    double cool = pow(T1/T0, 1.0/(double)iters);
    for(long long it=0; it<iters; it++){
        int r = (int)(xr()%(unsigned)R);
        int c = (int)(xr()%(unsigned)K);
        int a = M[r][c];
        int nb = (int)(xr()%3);
        if(nb==a) { T*=cool; continue; }
        int d = doflip(r,c,nb);
        if(d>=0 || drand() < exp((double)d/T)){
            if(score>bestscore){ bestscore=score; memcpy(bestM,M,sizeof(M)); }
        } else {
            doflip(r,c,a);
        }
        T*=cool;
    }
    /* final greedy polish */
    int improved=1;
    while(improved){
        improved=0;
        for(int r=0;r<R;r++)for(int c=0;c<K;c++){
            int a=M[r][c];
            for(int nb=0;nb<3;nb++){
                if(nb==a) continue;
                int d=doflip(r,c,nb);
                if(d>0){ improved=1; if(score>bestscore){bestscore=score;memcpy(bestM,M,sizeof(M));} a=nb; }
                else doflip(r,c,a);
            }
        }
    }
    if(score>bestscore){bestscore=score;memcpy(bestM,M,sizeof(M));}
    save(out);
    printf("BEST %d\n",bestscore);
    return 0;
}
