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
int score, bestScore;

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
    for(t=0;t<NT;t++){ memset(cnt[t],0,27); }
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
            lc1[c][k]=o[0]; lm1[c][k]=m[(o[0]==tr[t][0])?0:((o[0]==tr[t][1])?1:2)];
            lc2[c][k]=o[1]; lm2[c][k]=m[(o[1]==tr[t][0])?0:((o[1]==tr[t][1])?1:2)];
        }
    }
}
void writeout(const char*path){
    FILE*f=fopen(path,"w");
    for(int r=0;r<NROW;r++){ for(int c=0;c<NCOL;c++) fprintf(f,"%d%c",bestM[r][c], c==NCOL-1?'\n':' '); }
    fclose(f);
}

/* apply/undo a cell change; returns delta */
static inline int trymove(int r,int c,int w,int old){
    int delta=0, len=listLen[c];
    for(int k=0;k<len;k++){
        int t=lT[c][k];
        int p = old*lom[c][k] + M[r][lc1[c][k]]*lm1[c][k] + M[r][lc2[c][k]]*lm2[c][k];
        int p2 = p + (w-old)*lom[c][k];
        if(--cnt[t][p]==0) delta--;
        if(cnt[t][p2]++==0) delta++;
    }
    M[r][c]=w;
    return delta;
}
static inline void undomove(int r,int c,int old){
    int len=listLen[c];
    int cur=M[r][c];
    for(int k=0;k<len;k++){
        int t=lT[c][k];
        int p = old*lom[c][k] + M[r][lc1[c][k]]*lm1[c][k] + M[r][lc2[c][k]]*lm2[c][k];
        int p2 = p + (cur-old)*lom[c][k];
        cnt[t][p]++; cnt[t][p2]--;
    }
    M[r][c]=old;
}
/* steepest-ascent polish: repeatedly take best improving single-cell move */
void polish(double deadline){
    for(;;){
        if(now_s()>deadline) return;
        int br=-1,bc=-1,bw=-1,bd=0;
        for(int r=0;r<NROW;r++)for(int c=0;c<NCOL;c++){
            int old=M[r][c];
            for(int w=0;w<3;w++){ if(w==old) continue;
                int delta=0,len=listLen[c];
                for(int k=0;k<len;k++){
                    int t=lT[c][k];
                    int p = old*lom[c][k] + M[r][lc1[c][k]]*lm1[c][k] + M[r][lc2[c][k]]*lm2[c][k];
                    int p2 = p + (w-old)*lom[c][k];
                    if(cnt[t][p]==1) delta--;
                    if(cnt[t][p2]==0) delta++;
                }
                if(delta>bd){ bd=delta; br=r; bc=c; bw=w; }
            }
        }
        if(bd<=0) return;
        score += trymove(br,bc,bw,M[br][bc]);
        if(score>bestScore){ bestScore=score; memcpy(bestM,M,sizeof(M)); }
    }
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 10.0;
    int L = argc>2? atoi(argv[2]) : 10000;
    rs ^= (unsigned long long)(argc>3? atoi(argv[3]) : 12345)*2654435761ULL + 99;
    for(int i=0;i<1000;i++) xr();
    buildtables();
    for(int r=0;r<NROW;r++) for(int c=0;c<NCOL;c++) M[r][c]=rnd(3);
    score = compute();
    memcpy(bestM,M,sizeof(M)); bestScore=score;
    double t0=now_s();
    int *hist = malloc(sizeof(int)*L);
    for(int i=0;i<L;i++) hist[i]=score;
    long long it=0;
    double lastReport=0;
    while(1){
        if((it&4095)==0){ double el=now_s()-t0; if(el>tlimit) break;
            if(el-lastReport>2.0){ lastReport=el;
                fprintf(stderr,"it=%lld cur=%d best=%d t=%.1f\n",it,score,bestScore,el);
                writeout("/work/best.txt");
            }
        }
        int v = (int)(it % L);
        int r=rnd(NROW), c=rnd(NCOL);
        int old=M[r][c];
        int w=rnd(3); if(w==old) w=(w+1+rnd(2))%3;
        int delta = trymove(r,c,w,old);
        int ns = score+delta;
        if(ns >= score || ns >= hist[v]){
            score = ns;
            if(score>bestScore){ bestScore=score; memcpy(bestM,M,sizeof(M)); }
        } else {
            undomove(r,c,old);
        }
        if(score > hist[v]) hist[v]=score;
        it++;
    }
    fprintf(stderr,"pre-polish best=%d\n",bestScore);
    memcpy(M,bestM,sizeof(M)); score=compute();
    polish(t0+tlimit+3.0);
    if(score>bestScore){bestScore=score; memcpy(bestM,M,sizeof(M));}
    writeout("/work/best.txt");
    fprintf(stderr,"FINAL it=%lld best=%d\n",it,bestScore);
    printf("BEST %d\n",bestScore);
    /* histogram */
    for(int t=0;t<NT;t++){ int cc=0; for(int p=0;p<27;p++) if(cnt[t][p]) cc++; d[t]=cc; }
    int h[32]; memset(h,0,sizeof(h));
    for(int t=0;t<NT;t++) h[d[t]]++;
    for(int i=0;i<=27;i++) if(h[i]) fprintf(stderr,"d=%d : %d\n",i,h[i]);
    return 0;
}
