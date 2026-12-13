#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 24
static int n;
static int L[MAXN][MAXN];
static int pos[MAXN][MAXN];   /* pos[r][s] col of symbol s in row r */
static int rowpos[MAXN][MAXN];/* rowpos[c][s] row of symbol s in col c */
static int cnt[MAXN][MAXN];
static int total;

static inline int paircount(const int *a, const int *pb){
    int c=0;
    for(int x=0;x<n;x++){int d=pb[a[x]]; if(d>x && pb[a[d]]==x) c++;}
    return c;
}
static void compute_all(void){
    total=0;
    for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){int v=paircount(L[a],pos[b]);cnt[a][b]=cnt[b][a]=v;total+=v;}
}
static void upd_pos(int r){for(int c=0;c<n;c++)pos[r][L[r][c]]=c;}
static void upd_rowpos(int c){for(int r=0;r<n;r++)rowpos[c][L[r][c]]=r;}
static void load(const char*path){
    FILE*f=fopen(path,"r"); if(!f){fprintf(stderr,"no start %s\n",path);exit(1);}
    for(int r=0;r<n;r++)for(int c=0;c<n;c++){ if(fscanf(f,"%d",&L[r][c])!=1){fprintf(stderr,"bad input\n");exit(1);} }
    fclose(f);
    for(int r=0;r<n;r++)upd_pos(r);
    for(int c=0;c<n;c++)upd_rowpos(c);
    compute_all();
}
static void save(const char*path){
    FILE*f=fopen(path,"w");
    for(int r=0;r<n;r++){for(int c=0;c<n;c++){fprintf(f,c?" %d":"%d",L[r][c]);}fprintf(f,"\n");}
    fclose(f);
}
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int m){return (int)(rnd()%(unsigned long long)m);}
static inline double rndf(void){return (rnd()>>11)*(1.0/9007199254740992.0);}

static int BL[MAXN][MAXN]; static int best;

int main(int argc,char**argv){
    n=atoi(argv[1]);
    const char*start=argv[2]; const char*out=argv[3];
    double T0=atof(argv[4]), T1=atof(argv[5]), timelimit=atof(argv[6]);
    int seed=atoi(argv[7]); double psym=atof(argv[8]);
    rs^=(unsigned long long)seed*2654435761ULL+999;
    load(start);
    best=total; memcpy(BL,L,sizeof(L));
    fprintf(stderr,"start total=%d\n",total);
    int nl[MAXN], nl2[MAXN], cyc[MAXN], cyc2[MAXN];
    clock_t t0=clock(); double Tcur=T0; long long iter=0;
    int stag=0;
    while(1){
        if((iter&255)==0){
            double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
            if(el>timelimit) break;
            Tcur=T0*pow(T1/T0, el/timelimit);
        }
        iter++;
        if(rndf()<psym){
            /* 2-symbol trade */
            int s=rndi(n), s2=rndi(n); if(s==s2) continue;
            int r0=rndi(n);
            int k=0; int r=r0; int ok=1;
            while(1){
                int c=pos[r][s];
                int rn=rowpos[c][s2];
                cyc2[k++]=r;
                if(rn==r0) break;
                r=rn;
                if(k>n-1){ok=0;break;}
            }
            if(!ok||k<2) continue;
            /* apply: in each row of cycle swap symbols s and s2 */
            for(int i=0;i<k;i++){int rr=cyc2[i];int ca=pos[rr][s],cb=pos[rr][s2];L[rr][ca]=s2;L[rr][cb]=s;}
            /* recompute pos for those rows, rowpos for affected cols */
            int cols[MAXN]; int ncols=0;
            for(int i=0;i<k;i++){int rr=cyc2[i];upd_pos(rr);}
            /* affected columns: 2k of them; recompute rowpos for all columns touched */
            /* simply recompute rowpos for all n columns is O(n^2)=cheap enough? n=20 ->400 */
            for(int c=0;c<n;c++)upd_rowpos(c);
            int incy[MAXN]; for(int i=0;i<n;i++)incy[i]=0; for(int i=0;i<k;i++)incy[cyc2[i]]=1;
            int newvals[MAXN][MAXN];
            for(int i=0;i<k;i++){int rr=cyc2[i];for(int r3=0;r3<n;r3++){ if(r3==rr){newvals[i][r3]=0;continue;} newvals[i][r3]=paircount(L[rr],pos[r3]); } }
            int delta=0;
            for(int i=0;i<k;i++){int rr=cyc2[i];for(int r3=0;r3<n;r3++){ if(r3==rr) continue; if(incy[r3]&&r3<rr) continue; delta+=newvals[i][r3]-cnt[rr][r3]; }}
            int acc=0;
            if(delta>=0) acc=1; else if(rndf()<exp(delta/Tcur)) acc=1;
            if(acc){
                total+=delta;
                for(int i=0;i<k;i++){int rr=cyc2[i];for(int r3=0;r3<n;r3++){ if(r3==rr)continue; cnt[rr][r3]=cnt[r3][rr]=newvals[i][r3]; }}
                if(total>best){best=total;memcpy(BL,L,sizeof(L));save(out);fprintf(stderr,"iter %lld best %d\n",iter,best);}
            } else {
                /* revert */
                for(int i=0;i<k;i++){int rr=cyc2[i];int ca=pos[rr][s2],cb=pos[rr][s];L[rr][ca]=s;L[rr][cb]=s2;}
                for(int i=0;i<k;i++)upd_pos(cyc2[i]);
                for(int c=0;c<n;c++)upd_rowpos(c);
            }
        } else {
            int r1=rndi(n), r2=rndi(n); if(r1==r2) continue;
            int startc=rndi(n); int k=0,c=startc;
            while(1){ cyc[k++]=c; int d=pos[r2][L[r1][c]]; if(d==startc) break; c=d; if(k>n) break; }
            if(k<2) continue;
            memcpy(nl,L[r1],sizeof(int)*n); memcpy(nl2,L[r2],sizeof(int)*n);
            for(int i=0;i<k;i++){int cc=cyc[i];nl[cc]=L[r2][cc];nl2[cc]=L[r1][cc];}
            int delta=0;
            for(int r3=0;r3<n;r3++){ if(r3==r1||r3==r2) continue;
                delta+=paircount(nl,pos[r3])-cnt[r1][r3];
                delta+=paircount(nl2,pos[r3])-cnt[r2][r3];
            }
            int acc=0;
            if(delta>=0) acc=1; else if(rndf()<exp(delta/Tcur)) acc=1;
            if(acc){
                memcpy(L[r1],nl,sizeof(int)*n); memcpy(L[r2],nl2,sizeof(int)*n);
                upd_pos(r1); upd_pos(r2);
                for(int c2=0;c2<n;c2++){ upd_rowpos(c2); }
                for(int r3=0;r3<n;r3++){ if(r3==r1||r3==r2) continue;
                    cnt[r1][r3]=cnt[r3][r1]=paircount(L[r1],pos[r3]);
                    cnt[r2][r3]=cnt[r3][r2]=paircount(L[r2],pos[r3]);
                }
                total+=delta;
                if(total>best){best=total;memcpy(BL,L,sizeof(L));save(out);fprintf(stderr,"iter %lld best %d\n",iter,best);}
            }
        }
    }
    memcpy(L,BL,sizeof(L)); for(int r=0;r<n;r++)upd_pos(r); compute_all();
    save(out);
    printf("best %d final %d iters %lld\n",best,total,iter);
    return 0;
}
