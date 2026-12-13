#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef NN
#define NN 20
#endif
#define N NN

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(){ return (double)(rnd()>>11) * (1.0/9007199254740992.0); }

int L[N][N];
int cnt[N][N];      /* cnt[a][b], a<b */
long long total;
int bestL[N][N];
long long bestTotal = -1;

static inline int paircount(const int *ra, const int *rb){
    int pos[N], perm[N], vis[N];
    for(int c=0;c<N;c++) pos[rb[c]]=c;
    for(int c=0;c<N;c++) perm[c]=pos[ra[c]];
    memset(vis,0,sizeof(int)*N);
    int k=0;
    for(int c=0;c<N;c++){
        if(!vis[c]){ int len=0,u=c; while(!vis[u]){vis[u]=1;u=perm[u];len++;} if(len==2)k++; }
    }
    return k;
}

static void full_recount(void){
    total=0;
    for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){int v=paircount(L[a],L[b]); cnt[a][b]=v; total+=v;}
}

static void save_best(void){
    char fn[64];
    sprintf(fn,"best_%d.txt",N);
    FILE*f=fopen(fn,"w");
    for(int i=0;i<N;i++){for(int j=0;j<N;j++){ if(j)fputc(' ',f); fprintf(f,"%d",L[i][j]); } fputc('\n',f);}
    fclose(f);
}

static void note(long long t){
    if(t>bestTotal){ bestTotal=t; memcpy(bestL,L,sizeof(L)); save_best(); fprintf(stderr,"new best %lld\n",t); fflush(stderr); }
}

/* ---- column-swap helpers (for column moves: full recount after) ---- */

int main(int argc,char**argv){
    long long iters = argc>1? atoll(argv[1]) : 1000000;
    double T0 = argc>2? atof(argv[2]) : 2.0;
    double Tend = argc>3? atof(argv[3]) : 0.05;
    int mode = argc>4? atoi(argv[4]) : 1;
    unsigned long long seed = argc>5? strtoull(argv[5],0,10) : 12345;
    rs ^= seed*2654435761ULL+1;

    if(mode==0){ /* cyclic */
        for(int i=0;i<N;i++)for(int j=0;j<N;j++) L[i][j]=(i+j)%N;
    } else if(mode==1){ /* dihedral (order 2m) */
        int m=N/2;
        for(int a=0;a<N;a++)for(int b=0;b<N;b++){
            int e=a/m,k=a%m,e2=b/m,k2=b%m;
            int ee=(e+e2)%2;
            int kk=((k + (e==0? k2 : -k2))%m+m)%m;
            L[a][b]=ee*m+kk;
        }
    } else { /* mode 2: cyclic, then randomized by moves below */
        for(int i=0;i<N;i++)for(int j=0;j<N;j++) L[i][j]=(i+j)%N;
    }
    /* verify latin (debug) */
    full_recount();
    if(mode==2){
        /* randomize: apply many random row/col cycle swaps */
        for(int t=0;t<200*N;t++){
            int r1=ri(N),r2=ri(N); if(r1==r2) continue;
            int pos[N],perm[N],vis[N];
            for(int c=0;c<N;c++) pos[L[r2][c]]=c;
            for(int c=0;c<N;c++) perm[c]=pos[L[r1][c]];
            int cycStart[N],cycLen[N],ncyc=0;
            memset(vis,0,sizeof(int)*N);
            for(int c=0;c<N;c++) if(!vis[c]){ int u=c,len=0; while(!vis[u]){vis[u]=1;u=perm[u];len++;} cycStart[ncyc]=c;cycLen[ncyc]=len;ncyc++; }
            for(int q=0;q<ncyc;q++) if(rndd()<0.5){ int u=cycStart[q]; for(int s=0;s<cycLen[q];s++){int t2=L[r1][u];L[r1][u]=L[r2][u];L[r2][u]=t2; u=perm[u];} }
        }
        full_recount();
    }
    note(total);

    double T=T0;
    long long acc=0;
    int others[N];
    for(long long it=0; it<iters; it++){
        T = T0 * pow(Tend/T0, (double)it/(double)iters);
        if(rndd()<0.75){
            /* row-pair cycle swap */
            int r1=ri(N), r2=ri(N); if(r1==r2){ it--; continue; }
            int pos[N], perm[N], vis[N];
            for(int c=0;c<N;c++) pos[L[r2][c]]=c;
            for(int c=0;c<N;c++) perm[c]=pos[L[r1][c]];
            int cols[N], nc=0;
            memset(vis,0,sizeof(int)*N);
            /* choose a random cycle (weighted) or union */
            int ncyc=0; int cycStart[N], cycLen[N];
            for(int c=0;c<N;c++) if(!vis[c]){ int u=c,len=0; while(!vis[u]){vis[u]=1;u=perm[u];len++;} cycStart[ncyc]=c; cycLen[ncyc]=len; ncyc++; }
            memset(vis,0,sizeof(int)*N);
            double p = rndd();
            if(p<0.5){
                int pick=ri(ncyc); int u=cycStart[pick]; for(int t=0;t<cycLen[pick];t++){ cols[nc++]=u; u=perm[u]; }
            } else {
                for(int q=0;q<ncyc;q++){ int take = (rndd()<0.5); if(q==0&&!take&&ncyc>1){ if(rndd()<0.0) take=1; } if(take){int u=cycStart[q]; for(int t=0;t<cycLen[q];t++){cols[nc++]=u; u=perm[u];}} }
                if(nc==0){ int u=cycStart[0]; for(int t=0;t<cycLen[0];t++){cols[nc++]=u; u=perm[u];} }
            }
            /* old contributions */
            int no=0; for(int x=0;x<N;x++) if(x!=r1&&x!=r2) others[no++]=x;
            long long oldsum=0;
            for(int q=0;q<no;q++){ int x=others[q];
                oldsum += cnt[r1<x?r1:x][r1<x?x:r1];
                oldsum += cnt[r2<x?r2:x][r2<x?x:r2];
            }
            oldsum += cnt[r1<r2?r1:r2][r1<r2?r2:r1];
            /* apply swap */
            for(int q=0;q<nc;q++){ int c=cols[q]; int t=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=t; }
            long long newsum=0;
            for(int q=0;q<no;q++){ int x=others[q];
                int v1=paircount(L[r1],L[x]); cnt[r1<x?r1:x][r1<x?x:r1]=v1; newsum+=v1;
                int v2=paircount(L[r2],L[x]); cnt[r2<x?r2:x][r2<x?x:r2]=v2; newsum+=v2;
            }
            int v3=paircount(L[r1],L[r2]); cnt[r1<r2?r1:r2][r1<r2?r2:r1]=v3; newsum+=v3;
            long long nt = total - oldsum + newsum;
            long long delta = nt - total;
            int accept = (delta>=0) || (rndd() < exp((double)delta/T));
            if(accept){ total=nt; acc++; note(total); }
            else {
                /* revert */
                for(int q=0;q<nc;q++){ int c=cols[q]; int t=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=t; }
                /* restore cnt values */
                for(int q=0;q<no;q++){ int x=others[q];
                    int a=r1<x?r1:x,b=r1<x?x:r1; cnt[a][b]=paircount(L[a],L[b]);
                    a=r2<x?r2:x;b=r2<x?x:r2; cnt[a][b]=paircount(L[a],L[b]);
                }
                {int a=r1<r2?r1:r2,b=r1<r2?r2:r1; cnt[a][b]=paircount(L[a],L[b]);}
            }
        } else {
            /* column-pair cycle swap, then full recount */
            int c1=ri(N), c2=ri(N); if(c1==c2){ it--; continue; }
            int pos[N], perm[N], vis[N];
            for(int r=0;r<N;r++) pos[L[r][c2]]=r;
            for(int r=0;r<N;r++) perm[r]=pos[L[r][c1]];
            int rows[N], nr=0;
            int ncyc=0; int cycStart[N], cycLen[N];
            memset(vis,0,sizeof(int)*N);
            for(int r=0;r<N;r++) if(!vis[r]){ int u=r,len=0; while(!vis[u]){vis[u]=1;u=perm[u];len++;} cycStart[ncyc]=r; cycLen[ncyc]=len; ncyc++; }
            if(rndd()<0.5){ int pick=ri(ncyc); int u=cycStart[pick]; for(int t=0;t<cycLen[pick];t++){rows[nr++]=u; u=perm[u];} }
            else { for(int q=0;q<ncyc;q++){ if(rndd()<0.5){int u=cycStart[q]; for(int t=0;t<cycLen[q];t++){rows[nr++]=u; u=perm[u];}} } if(nr==0){int u=cycStart[0]; for(int t=0;t<cycLen[0];t++){rows[nr++]=u; u=perm[u];}} }
            for(int q=0;q<nr;q++){ int r=rows[q]; int t=L[r][c1]; L[r][c1]=L[r][c2]; L[r][c2]=t; }
            long long old = total;
            full_recount();
            long long delta = total - old;
            if(delta>=0 || rndd() < exp((double)delta/T)){ acc++; note(total); }
            else {
                for(int q=0;q<nr;q++){ int r=rows[q]; int t=L[r][c1]; L[r][c1]=L[r][c2]; L[r][c2]=t; }
                full_recount();
            }
        }
    }
    printf("mode %d T0 %g best %lld (accept rate %.3f)\n",mode,T0,bestTotal,(double)acc/(double)iters);
    /* write best */
    FILE*f=fopen("out.txt","w");
    for(int i=0;i<N;i++){for(int j=0;j<N;j++){ if(j)fputc(' ',f); fprintf(f,"%d",bestL[i][j]); } fputc('\n',f);}
    fclose(f);
    return 0;
}
