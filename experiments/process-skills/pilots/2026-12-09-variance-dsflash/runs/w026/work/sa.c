#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define NROW 31
#define NCOL 16
#define NT 560

int M[NROW][NCOL];
int bestM[NROW][NCOL];
int tr[NT][3];
unsigned char cnt[NT][27];
int d[NT];
int score;

/* per-column lists */
int listLen[NCOL];
int lT[NCOL][105], lom[NCOL][105], lc1[NCOL][105], lm1[NCOL][105], lc2[NCOL][105], lm2[NCOL][105];

static inline double now_s(void){
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
    return ts.tv_sec + 1e-9*ts.tv_nsec;
}

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline unsigned rnd(unsigned n){ return (unsigned)((xr()>>11)%n); }

int compute(void){
    int i,j,l,t,r,s=0;
    memset(cnt,0,sizeof(cnt));
    for(t=0;t<NT;t++){ i=tr[t][0]; j=tr[t][1]; l=tr[t][2];
        for(r=0;r<NROW;r++) cnt[t][9*M[r][i]+3*M[r][j]+M[r][l]]++;
    }
    for(t=0;t<NT;t++){ int c=0; for(int p=0;p<27;p++) if(cnt[t][p]) c++; d[t]=c; s+=c; }
    return s;
}

void buildtables(void){
    int t=0,i,j,l,c;
    for(i=0;i<NCOL;i++) for(j=i+1;j<NCOL;j++) for(l=j+1;l<NCOL;l++){ tr[t][0]=i;tr[t][1]=j;tr[t][2]=l;t++; }
    for(c=0;c<NCOL;c++){
        listLen[c]=0;
        for(t=0;t<NT;t++){
            int pos=-1;
            for(int q=0;q<3;q++) if(tr[t][q]==c) pos=q;
            if(pos<0) continue;
            int k=listLen[c]++;
            lT[c][k]=t;
            int m[3]={9,3,1};
            lom[c][k]=m[pos];
            int o[2],oo=0;
            for(int q=0;q<3;q++) if(q!=pos) o[oo++]=tr[t][q];
            lc1[c][k]=o[0]; lm1[c][k]=m[o[0]==tr[t][0]?0:(o[0]==tr[t][1]?1:2)];
            lc2[c][k]=o[1]; lm2[c][k]=m[o[1]==tr[t][0]?0:(o[1]==tr[t][1]?1:2)];
        }
    }
}

void writeout(const char*path){
    FILE*f=fopen(path,"w");
    for(int r=0;r<NROW;r++){ for(int c=0;c<NCOL;c++) fprintf(f,"%d%c",bestM[r][c], c==NCOL-1?'\n':' '); }
    fclose(f);
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 10.0;
    rs ^= (unsigned long long)(argc>2? atoi(argv[2]) : 12345)*2654435761ULL + 99;
    for(int i=0;i<1000;i++) xr();
    buildtables();
    /* random init */
    for(int r=0;r<NROW;r++) for(int c=0;c<NCOL;c++) M[r][c]=rnd(3);
    score = compute();
    memcpy(bestM,M,sizeof(M));
    int bestScore = score;
    double t0=now_s();
    double T=3.0;
    long long iters=0, sinceBest=0;
    double expthr[64];
    int curThr=-1;
    while(1){
        if((iters & 1023)==0 && now_s()-t0 > tlimit) break;
        if(T!=curThr){ /* rebuild table each epoch */ }
        /* epoch of 20000 moves at fixed T */
        for(int dd=0;dd<32;dd++) expthr[dd]=exp(-(double)dd/T);
        long long moves=20000;
        for(long long q=0;q<moves;q++){
            int r=rnd(NROW), c=rnd(NCOL);
            int old=M[r][c];
            int w=rnd(3); if(w==old) w=(w+1+rnd(2))%3;
            int delta=0;
            int len=listLen[c];
            for(int k=0;k<len;k++){
                int t=lT[c][k];
                int p = old*lom[c][k] + M[r][lc1[c][k]]*lm1[c][k] + M[r][lc2[c][k]]*lm2[c][k];
                int p2 = p + (w-old)*lom[c][k];
                if(--cnt[t][p]==0) delta--;
                if(cnt[t][p2]++==0) delta++;
            }
            int acc;
            if(delta>=0) acc=1;
            else {
                int ad=-delta; if(ad>31) ad=31;
                double u=(double)(xr()>>11)*(1.0/9007199254740992.0);
                acc = u < expthr[ad];
            }
            if(acc){
                M[r][c]=w; score+=delta;
                if(score>bestScore){ bestScore=score; memcpy(bestM,M,sizeof(M)); sinceBest=0; }
            } else {
                /* undo */
                for(int k=0;k<len;k++){
                    int t=lT[c][k];
                    int p = old*lom[c][k] + M[r][lc1[c][k]]*lm1[c][k] + M[r][lc2[c][k]]*lm2[c][k];
                    int p2 = p + (w-old)*lom[c][k];
                    cnt[t][p]++; cnt[t][p2]--;
                }
            }
            iters++; sinceBest++;
        }
        T *= 0.93;
        if(T < 0.25){ T = 2.5; /* reheat from best */
            memcpy(M,bestM,sizeof(M)); score=bestScore;
            /* recompute cnt from bestM */
            for(int t=0;t<NT;t++){ memset(cnt[t],0,27); }
            for(int t=0;t<NT;t++){ int i=tr[t][0],j=tr[t][1],l=tr[t][2];
                for(int r=0;r<NROW;r++) cnt[t][9*M[r][i]+3*M[r][j]+M[r][l]]++;
            }
        }
        if((iters % 2000000) < 20000){
            fprintf(stderr,"it=%lld score=%d best=%d T=%.3f t=%.1f\n",iters,score,bestScore,T,now_s()-t0);
            writeout("/work/best.txt");
        }
    }
    writeout("/work/best.txt");
    fprintf(stderr,"FINAL it=%lld score=%d best=%d\n",iters,score,bestScore);
    printf("BEST %d\n",bestScore);
    return 0;
}
