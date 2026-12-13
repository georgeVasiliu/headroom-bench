#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 20
int n;
int L[MAXN][MAXN];
int tv[MAXN][MAXN];
long long total;
int tau[MAXN], seen[MAXN];

static unsigned long long rnd_state;
static inline unsigned long long xr(void){ rnd_state^=rnd_state<<13; rnd_state^=rnd_state>>7; rnd_state^=rnd_state<<17; return rnd_state; }
static inline int rnd(int m){ return (int)(xr()%(unsigned long long)m); }

int comp_t(int r1,int r2){
    for(int c=0;c<n;c++) tau[L[r1][c]]=L[r2][c];
    for(int i=0;i<n;i++) seen[i]=0;
    int t=0;
    for(int x=0;x<n;x++){
        if(!seen[x] && tau[x]!=x){
            int y=x,len=0;
            while(!seen[y]){ seen[y]=1; y=tau[y]; len++; }
            if(len==2) t++;
        }
    }
    return t;
}

void init_tv(void){
    total=0;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++) tv[i][j]=0;
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){ int v=comp_t(i,j); tv[i][j]=tv[j][i]=v; total+=v; }
}

int read_file(const char*fn){
    FILE*f=fopen(fn,"r"); if(!f){fprintf(stderr,"cannot open %s\n",fn);return 0;}
    char line[8192]; int row=0; n=-1;
    while(fgets(line,sizeof line,f)){
        int vals[MAXN], k=0; char*p=line; int off=0;
        while(k<MAXN && sscanf(p,"%d%n",&vals[k],&off)==1){ p+=off; k++; }
        if(k==0) continue;
        if(n<0) n=k;
        if(k!=n){ fprintf(stderr,"ragged\n"); return 0; }
        for(int i=0;i<k;i++) L[row][i]=vals[i];
        row++;
    }
    if(n<0){fprintf(stderr,"empty\n");return 0;}
    fclose(f);
    if(n<=0){fprintf(stderr,"empty\n");return 0;}
    return 1;
}

void write_file(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<n;i++){ for(int j=0;j<n;j++){ fprintf(f,"%d",L[i][j]); if(j<n-1) fputc(' ',f);} fputc('\n',f);} 
    fclose(f);
}

/* recompute tv for pairs involving row r */
void upd_row(int r){
    for(int j=0;j<n;j++) if(j!=r){ int v=comp_t(r,j); total += v - tv[r][j]; tv[r][j]=v; tv[j][r]=v; }
}

int rows_changed[8]; int nrch;
void do_update(void){
    /* for each changed row, subtract old contributions then recompute all pairs among changed+others */
    /* simpler: collect all pairs involving changed rows, recompute */
    for(int a=0;a<nrch;a++){ int r=rows_changed[a];
        for(int j=0;j<n;j++) if(j!=r) total -= tv[r][j];
    }
    /* zero out to avoid double counting pairs among changed rows */
    for(int a=0;a<nrch;a++){ int r=rows_changed[a]; for(int j=0;j<n;j++) if(j!=r){ tv[r][j]=0; tv[j][r]=0; } }
    for(int a=0;a<nrch;a++){ int r=rows_changed[a];
        for(int j=0;j<n;j++) if(j!=r && tv[r][j]==0 && tv[j][r]==0){
            int v=comp_t(r,j); tv[r][j]=v; tv[j][r]=v; total+=v;
        }
    }
    /* problem: pairs among changed rows were zeroed both, recomputed once ok; but pairs with j unchanged that had genuine 0 also recomputed - fine */
}

int main(int argc,char**argv){
    const char* initfn = argv[1];
    const char* outfn = argv[2];
    long long seed = atoll(argv[3]);
    double timelimit = atof(argv[4]);
    double T0 = atof(argv[5]);
    double T1 = atof(argv[6]);
    rnd_state = seed*2654435761ULL + 12345;
    if(!read_file(initfn)) return 1;
    init_tv();
    long long best = total;
    int bestL[MAXN][MAXN]; memcpy(bestL,L,sizeof L);
    fprintf(stderr,"init n=%d score=%lld\n",n,total);
    clock_t c0=clock();
    long long iters=0, acc=0;
    double T=T0;
    while(1){
        if((iters&1023)==0){
            double el=(double)(clock()-c0)/CLOCKS_PER_SEC;
            if(el>timelimit) break;
            double frac = el/timelimit;
            T = T0*pow(T1/T0, frac);
        }
        iters++;
        int type = rnd(100);
        if(type<50){
            /* 2-row cycle swap */
            int r1=rnd(n), r2=rnd(n); if(r1==r2) continue;
            /* compute cycles of tau */
            for(int c=0;c<n;c++) tau[L[r1][c]]=L[r2][c];
            static int cyc_id[MAXN]; static int ncyc;
            for(int i=0;i<n;i++) seen[i]=0;
            ncyc=0;
            for(int x=0;x<n;x++) if(!seen[x]){ int y=x; while(!seen[y]){seen[y]=1; cyc_id[y]=ncyc; y=tau[y];} ncyc++; }
            /* choose subset of cycles */
            static int chosen[MAXN]; int any=0;
            for(int i=0;i<ncyc;i++){ chosen[i] = (rnd(4)==0); if(chosen[i]) any=1; }
            if(!any) chosen[rnd(ncyc)]=1;
            int cols[MAXN], nc=0;
            for(int x=0;x<n;x++) if(chosen[cyc_id[x]]){ /* x is a symbol; find its column */ }
            /* need columns: for column c, symbol is L[r1][c] */
            for(int c=0;c<n;c++) if(chosen[cyc_id[L[r1][c]]]) cols[nc++]=c;
            /* apply swap of rows r1,r2 on those columns */
            for(int i=0;i<nc;i++){ int c=cols[i]; int t=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=t; }
            /* new score for affected pairs */
            long long oldsum=0,newsum=0;
            for(int j=0;j<n;j++) if(j!=r1&&j!=r2){ oldsum+=tv[r1][j]+tv[r2][j]; }
            oldsum += tv[r1][r2];
            for(int j=0;j<n;j++) if(j!=r1&&j!=r2){ newsum+=comp_t(r1,j)+comp_t(r2,j); }
            newsum += comp_t(r1,r2);
            double d = (double)(newsum-oldsum);
            if(d>=0 || (double)rnd(1000000)/1000000.0 < exp(d/T)){
                acc++;
                for(int j=0;j<n;j++) if(j!=r1&&j!=r2){ int a=comp_t(r1,j),b=comp_t(r2,j); tv[r1][j]=tv[j][r1]=a; tv[r2][j]=tv[j][r2]=b; }
                tv[r1][r2]=tv[r2][r1]=comp_t(r1,r2);
                total += newsum-oldsum;
                if(total>best){ best=total; memcpy(bestL,L,sizeof L); }
            } else {
                for(int i=0;i<nc;i++){ int c=cols[i]; int t=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=t; }
            }
        } else {
            /* 3-cycle trade */
            int r1=rnd(n),r2=rnd(n),r3=rnd(n);
            if(r1==r2||r2==r3||r1==r3) continue;
            int c1=rnd(n),c2=rnd(n),c3=rnd(n);
            if(c1==c2||c2==c3||c1==c3) continue;
            int s1=L[r1][c1],s2=L[r2][c2],s3=L[r3][c3];
            /* need s2 not in row r1 nor col c1 */
            int ok=1;
            for(int c=0;c<n;c++) if(L[r1][c]==s2){ok=0;break;}
            if(ok) for(int r=0;r<n;r++) if(L[r][c1]==s2){ok=0;break;}
            if(ok){ for(int c=0;c<n;c++) if(L[r2][c]==s3){ok=0;break;} }
            if(ok){ for(int r=0;r<n;r++) if(L[r][c2]==s3){ok=0;break;} }
            if(ok){ for(int c=0;c<n;c++) if(L[r3][c]==s1){ok=0;break;} }
            if(ok){ for(int r=0;r<n;r++) if(L[r][c3]==s1){ok=0;break;} }
            if(!ok) continue;
            L[r1][c1]=s2; L[r2][c2]=s3; L[r3][c3]=s1;
            int rr[3]={r1,r2,r3};
            long long oldsum=0,newsum=0;
            for(int a=0;a<3;a++){ int r=rr[a]; for(int j=0;j<n;j++) if(j!=r){ oldsum+=tv[r][j]; } }
            /* pairs among the three counted twice; subtract one copy */
            oldsum -= tv[r1][r2]+tv[r1][r3]+tv[r2][r3];
            for(int a=0;a<3;a++){ int r=rr[a]; for(int j=0;j<n;j++) if(j!=r){ newsum+=comp_t(r,j); } }
            newsum -= comp_t(r1,r2)+comp_t(r1,r3)+comp_t(r2,r3);
            double d=(double)(newsum-oldsum);
            if(d>=0 || (double)rnd(1000000)/1000000.0 < exp(d/T)){
                acc++;
                for(int a=0;a<3;a++){ int r=rr[a]; for(int j=0;j<n;j++) if(j!=r){ int v=comp_t(r,j); tv[r][j]=tv[j][r]=v; } }
                total += newsum-oldsum;
                if(total>best){ best=total; memcpy(bestL,L,sizeof L); }
            } else {
                L[r1][c1]=s1; L[r2][c2]=s2; L[r3][c3]=s3;
            }
        }
    }
    memcpy(L,bestL,sizeof L);
    write_file(outfn);
    fprintf(stderr,"done iters=%lld acc=%lld best=%lld\n",iters,acc,best);
    printf("%lld\n",best);
    return 0;
}
