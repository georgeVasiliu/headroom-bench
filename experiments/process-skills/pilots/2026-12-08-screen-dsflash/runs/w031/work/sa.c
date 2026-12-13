#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#define R 31
#define K 16
#define NT 560

int M[R][K];
int trip[NT][3];
int nent;
/* per column entries */
int eT[K][120], eIdxW[K][120], eA[K][120], eB[K][120], eC2[K][120];
int eN[K];
uint8_t cnt[NT*27];
int score;

static inline uint32_t rnd(uint64_t *s){ *s^=*s<<13; *s^=*s>>7; *s^=*s<<17; return (uint32_t)(*s>>11);}

int main(int argc,char**argv){
    int seed = argc>1?atoi(argv[1]):12345;
    long long iters = argc>2?atoll(argv[2]):20000000LL;
    double T0 = argc>3?atof(argv[3]):2.0;
    double T1 = argc>4?atof(argv[4]):0.03;
    const char* inpath = argc>5?argv[5]:"";
    const char* outpath = argc>6?argv[6]:"best.txt";
    uint64_t s = seed*2862933555777941757ULL + 3037000493ULL;
    if(!s) s=88172645463325252ULL;
    /* enumerate triples */
    int t=0;
    for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){
        trip[t][0]=i;trip[t][1]=j;trip[t][2]=l;
        for(int qq=0;qq<3;qq++){ int q = qq==0?i:(qq==1?j:l);
            eT[q][eN[q]]=t; eA[q][eN[q]]=i;eB[q][eN[q]]=j;eC2[q][eN[q]]=l;
            eIdxW[q][eN[q]] = (i==q)?9:((j==q)?3:1);
            eN[q]++; }
        t++;
    }
    nent=t;
    if(strlen(inpath)>0){
        FILE*f=fopen(inpath,"r"); if(!f){printf("noinput\n");return 1;}
        for(int r=0;r<R;r++)for(int c=0;c<K;c++){ if(fscanf(f,"%d",&M[r][c])!=1){printf("badinput\n");return 1;} }
        fclose(f);
    } else {
        for(int r=0;r<R;r++)for(int c=0;c<K;c++) M[r][c]=(int)(rnd(&s)%3);
    }
    /* init counts */
    memset(cnt,0,sizeof(cnt));
    for(int tt=0;tt<NT;tt++){
        int i=trip[tt][0],j=trip[tt][1],l=trip[tt][2];
        for(int r=0;r<R;r++) cnt[tt*27 + 9*M[r][i]+3*M[r][j]+M[r][l]]++;
    }
    score=0;
    for(int tt=0;tt<NT;tt++){ int c=0; for(int q=0;q<27;q++) if(cnt[tt*27+q]) c++; score+=c; }

    int bestScore=score;
    int bestM[R][K]; memcpy(bestM,M,sizeof(M));

    /* delta tables for affected entries */
    int aT[120],aOld[120],aNew[120];
    double temps[4096];
    long long chunk = iters/4096; if(chunk<1) chunk=1;
    double T=T0;
    long long it=0;
    int sinceSave=0;
    while(it<iters){
        /* refresh accept table for current T */
        double lt=T;
        for(int d=-120;d<=120;d++) temps[d+120]= (d>=0)?1.0:exp((double)d/lt);
        long long end = it+chunk; if(end>iters) end=iters;
        for(;it<end;it++){
            int r=(int)(rnd(&s)%R);
            int c=(int)(rnd(&s)%K);
            int ov=M[r][c];
            int nv=ov+1+(int)(rnd(&s)%2); if(nv>2) nv-=3;
            int ne=eN[c];
            int delta=0;
            int *Ti=eT[c],*Ai=eA[c],*Bi=eB[c],*Ci=eC2[c],*Wi=eIdxW[c];
            for(int e=0;e<ne;e++){
                int tt=Ti[e];
                int base = 9*M[r][Ai[e]]+3*M[r][Bi[e]]+M[r][Ci[e]];
                int o=base; int n=base+Wi[e]*(nv-ov);
                aT[e]=tt; aOld[e]=o; aNew[e]=n;
                int co=cnt[tt*27+o], cn=cnt[tt*27+n];
                if(co==1) delta--;
                if(cn==0) delta++;
            }
            double p = temps[delta+120];
            if(delta>=0 || (rnd(&s)*2.3283064e-10) < p){
                score+=delta;
                M[r][c]=nv;
                for(int e=0;e<ne;e++){
                    int tt=aT[e];
                    cnt[tt*27+aOld[e]]--;
                    cnt[tt*27+aNew[e]]++;
                }
                if(score>bestScore){ bestScore=score; memcpy(bestM,M,sizeof(M));
                    FILE*f=fopen(outpath,"w");
                    for(int rr=0;rr<R;rr++){ for(int cc=0;cc<K;cc++) fprintf(f,cc?" %d":"%d",M[rr][cc]); fprintf(f,"\n"); }
                    fclose(f);
                }
            }
        }
        it=end;
        /* geometric cooling */
        double frac = (double)it/(double)iters;
        T = T0*pow(T1/T0, frac);
    }
    printf("seed %d best %d\n",seed,bestScore);
    return 0;
}
