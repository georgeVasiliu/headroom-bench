#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define N 47
#define NC (N*N)
#define NPMAX 16000
#define MAXP 400

static int pl[NPMAX][7];
static int np=0;
static int csr_start[NC+1];
static int *csr_list=NULL;

static char used[NC];
static char pfeas[NPMAX];
static int cnt[NC];
static int mark[NPMAX]; static int stamp=0;
static int chosen[MAXP]; static int nchosen=0;
static int bestsol[MAXP]; static int nbest=0;

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long rnd64(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline int rnd(int n){ return (int)(rnd64()%(unsigned long long)n); }
static inline double rndd(){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }

static int shapes[8][7][2];
static int nsh=0;

static void norm(int s[7][2],int out[7][2]){
    int mx=1000,my=1000,i;
    for(i=0;i<7;i++){ if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1]; }
    for(i=0;i<7;i++){ out[i][0]=s[i][0]-mx; out[i][1]=s[i][1]-my; }
}
static int same(int a[7][2],int b[7][2]){
    int i,j,found;
    for(i=0;i<7;i++){
        found=0;
        for(j=0;j<7;j++) if(a[i][0]==b[j][0]&&a[i][1]==b[j][1]){found=1;break;}
        if(!found) return 0;
    }
    return 1;
}
static void addshape(int s[7][2]){
    int out[7][2],i;
    norm(s,out);
    for(i=0;i<nsh;i++) if(same(shapes[i],out)) return;
    for(i=0;i<7;i++){shapes[nsh][i][0]=out[i][0];shapes[nsh][i][1]=out[i][1];}
    nsh++;
}
static void build(void){
    int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cur[7][2],tmp[7][2],i,k;
    for(i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
    for(k=0;k<4;k++){
        for(i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
        for(i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
        addshape(cur);
        for(i=0;i<7;i++){tmp[i][0]=-cur[i][0];tmp[i][1]=cur[i][1];}
        addshape(tmp);
    }
    for(i=0;i<nsh;i++){
        int w=0,h=0;
        for(k=0;k<7;k++){ if(shapes[i][k][0]+1>w)w=shapes[i][k][0]+1; if(shapes[i][k][1]+1>h)h=shapes[i][k][1]+1;}
        for(int tx=0;tx+w<=N;tx++)for(int ty=0;ty+h<=N;ty++){
            for(k=0;k<7;k++) pl[np][k]=(shapes[i][k][1]+ty)*N+(shapes[i][k][0]+tx);
            np++;
        }
    }
    int *count=calloc(NC+1,sizeof(int));
    for(int p=0;p<np;p++)for(k=0;k<7;k++) count[pl[p][k]]++;
    csr_start[0]=0;
    for(int c=0;c<NC;c++) csr_start[c+1]=csr_start[c]+count[c];
    csr_list=malloc(sizeof(int)*csr_start[NC]);
    int *pos=malloc(sizeof(int)*NC);
    for(int c=0;c<NC;c++)pos[c]=csr_start[c];
    for(int p=0;p<np;p++)for(k=0;k<7;k++){int c=pl[p][k]; csr_list[pos[c]++]=p;}
    free(count);free(pos);
}
static void recompute(void){
    int c,p,i;
    for(p=0;p<np;p++){
        char ok=1;
        for(i=0;i<7;i++) if(used[pl[p][i]]){ok=0;break;}
        pfeas[p]=ok;
    }
    memset(cnt,0,sizeof(int)*NC);
    for(p=0;p<np;p++) if(pfeas[p]) for(i=0;i<7;i++) cnt[pl[p][i]]++;
}
static void place(int p){
    int i,j;
    for(i=0;i<7;i++) used[pl[p][i]]=1;
    stamp++;
    for(i=0;i<7;i++){
        int c=pl[p][i];
        for(j=csr_start[c];j<csr_start[c+1];j++){
            int q=csr_list[j];
            if(mark[q]==stamp) continue;
            mark[q]=stamp;
            if(pfeas[q]){ pfeas[q]=0; for(int x=0;x<7;x++) cnt[pl[q][x]]--; }
        }
    }
    chosen[nchosen++]=p;
}
static void remove_piece_idx(int idx){
    int p=chosen[idx];
    chosen[idx]=chosen[nchosen-1]; nchosen--;
    for(int x=0;x<7;x++) used[pl[p][x]]=0;
}
static void unplace_all(void){
    for(int i=0;i<nchosen;i++) for(int x=0;x<7;x++) used[pl[chosen[i]][x]]=0;
    nchosen=0;
}
static void restore(int *sol,int n){
    unplace_all();
    recompute();
    for(int i=0;i<n;i++) place(sol[i]);
}
static int cand[64];
static int greedy_run(int useheur){
    while(1){
        int best=-1,bc=1<<30;
        for(int c=0;c<NC;c++){
            if(used[c]) continue;
            int v=cnt[c];
            if(v<=0) continue;
            if(v<bc){bc=v;best=c;if(v==1)break;}
        }
        if(best<0) break;
        int n=0;
        for(int j=csr_start[best];j<csr_start[best+1];j++){
            int q=csr_list[j];
            if(pfeas[q]) cand[n++]=q;
        }
        if(n==0) { cnt[best]=0; continue; }
        int pick;
        if(useheur && n>1){
            double bs=-1e18; int bi=cand[rnd(n)];
            for(int i=0;i<n;i++){
                int q=cand[i]; double s=0;
                for(int x=0;x<7;x++){ int cc=cnt[pl[q][x]]; s+= 1.0/(cc>0?cc:1); }
                s += 1e-6*rndd();
                if(s>bs){bs=s;bi=q;}
            }
            pick=bi;
        } else pick=cand[rnd(n)];
        place(pick);
    }
    return nchosen;
}
static void savebest(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<nbest;i++){
        for(int x=0;x<7;x++){
            int c=pl[bestsol[i]][x];
            fprintf(f,"%d %d",c%N,c/N);
            if(x<6)fputc(' ',f);
        }
        fputc('\n',f);
    }
    fclose(f);
}
static void load_sol(const char*fn);
int main(int argc,char**argv){
    double tlim=atof(argv[1]);
    build();
    fprintf(stderr,"placements %d shapes %d\n",np,nsh);
    clock_t t0=clock();
    memset(used,0,sizeof(used)); memset(mark,0,sizeof(mark));
    long long iter=0;
    /* initial greedy runs */
    if(argc>2) load_sol(argv[2]);
    for(int t=0;t<6;t++){
        rngstate^=rnd64()+t*0x9E3779B97F4A7C15ULL;
        unplace_all(); recompute();
        int r=greedy_run(t&1);
        if(r>nbest){ nbest=r; memcpy(bestsol,chosen,sizeof(int)*nchosen); }
    }
    fprintf(stderr,"init best %d\n",nbest);
    savebest("best.txt");
    int cur_ok=0;
    while(1){
        iter++;
        if((iter&7)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
        rngstate^=rnd64()+iter*0x9E3779B97F4A7C15ULL;
        /* choose ruin center: bias towards holes */
        int cx,cy;
        if((iter%4)!=0){
            /* pick a random empty cell */
            int tries=0,c=-1;
            while(tries<40){ int t=rnd(NC); if(!used[t]){c=t;break;} tries++; }
            if(c<0) c=rnd(NC);
            cx=c%N; cy=c/N;
        } else { cx=rnd(N); cy=rnd(N); }
        int r=2+rnd(9);
        /* remove pieces intersecting box */
        for(int i=nchosen-1;i>=0;i--){
            int p=chosen[i]; int hit=0;
            for(int x=0;x<7;x++){
                int cc=pl[p][x]; int px=cc%N, py=cc/N;
                int dx=px-cx; if(dx<0)dx=-dx; int dy=py-cy; if(dy<0)dy=-dy;
                if(dx<=r&&dy<=r){hit=1;break;}
            }
            if(hit) remove_piece_idx(i);
        }
        recompute();
        greedy_run(iter&1);
        if(nchosen>=nbest){
            nbest=nchosen; memcpy(bestsol,chosen,sizeof(int)*nchosen);
            if((iter%50)==0) savebest("best.txt");
        } else {
            restore(bestsol,nbest);
        }
        if((iter&1023)==0) fprintf(stderr,"iter %lld best %d time %.2f\n",iter,nbest,(double)(clock()-t0)/CLOCKS_PER_SEC);
    }
    fprintf(stderr,"done iter %lld best %d\n",iter,nbest);
    savebest("best.txt");
    return 0;
}
#include "loader.c"
