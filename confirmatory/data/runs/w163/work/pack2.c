#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define N 47
#define NC (N*N)
#define PS 7
#define MAXP 20000
static int np=0;
static int pl[MAXP][PS];
static int cl[NC][80]; static int cln[NC];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>16); }
static int shapes[8][PS][2]; static int nshapes=0;
static void norm(int s[PS][2],int o[PS][2]){int mx=99,my=99,i;for(i=0;i<PS;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}for(i=0;i<PS;i++){o[i][0]=s[i][0]-mx;o[i][1]=s[i][1]-my;}}
static int same(int a[PS][2],int b[PS][2]){int ca[PS],cb[PS],i,j,t;for(i=0;i<PS;i++){ca[i]=a[i][0]*100+a[i][1];cb[i]=b[i][0]*100+b[i][1];}for(i=0;i<PS;i++)for(j=i+1;j<PS;j++){if(ca[j]<ca[i]){t=ca[i];ca[i]=ca[j];ca[j]=t;}if(cb[j]<cb[i]){t=cb[i];cb[i]=cb[j];cb[j]=t;}}for(i=0;i<PS;i++)if(ca[i]!=cb[i])return 0;return 1;}
static void addshape(int s[PS][2]){int o[PS][2],i;norm(s,o);for(i=0;i<nshapes;i++)if(same(shapes[i],o))return;for(i=0;i<PS;i++){shapes[nshapes][i][0]=o[i][0];shapes[nshapes][i][1]=o[i][1];}nshapes++;}
static void gens(void){int b[PS][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};int c[PS][2],t[PS][2],m[PS][2],i,r;for(i=0;i<PS;i++){c[i][0]=b[i][0];c[i][1]=b[i][1];}for(r=0;r<4;r++){for(i=0;i<PS;i++){t[i][0]=c[i][1];t[i][1]=-c[i][0];}for(i=0;i<PS;i++){c[i][0]=t[i][0];c[i][1]=t[i][1];}addshape(c);for(i=0;i<PS;i++){m[i][0]=-c[i][0];m[i][1]=c[i][1];}addshape(m);}}
static void genpl(void){int s,i,dx,dy,bw,bh;for(s=0;s<nshapes;s++){bw=0;bh=0;for(i=0;i<PS;i++){if(shapes[s][i][0]>bw)bw=shapes[s][i][0];if(shapes[s][i][1]>bh)bh=shapes[s][i][1];}for(dx=0;dx+bw<N;dx++)for(dy=0;dy+bh<N;dy++){for(i=0;i<PS;i++)pl[np][i]=(shapes[s][i][1]+dy)*N+shapes[s][i][0]+dx;np++;}}for(i=0;i<NC;i++)cln[i]=0;for(s=0;s<np;s++)for(i=0;i<PS;i++){int c=pl[s][i];cl[c][cln[c]++]=s;}}

static int W[16];
static inline int wf(int c){ return W[c<15?c:15]; }
static int cnt[NC];
static int sol[MAXP]; static int K;
static int badlist[NC*4], badpos[NC], nbad; /* cells with cnt!=1 */
static int zerolist[NC], zeropos[NC], nzero; /* cells with cnt==0 */
static int clist[NC][32], clenn[NC]; /* pieces covering cell */
static long energy;

static void addbad(int c){
    if(badpos[c]>=0) return;
    badpos[c]=nbad; badlist[nbad++]=c;
}
static void rembad(int c){
    if(badpos[c]<0) return;
    int i=badpos[c], l=badlist[--nbad];
    badlist[i]=l; badpos[l]=i; badpos[c]=-1;
}
static void addzero(int c){ if(zeropos[c]>=0)return; zeropos[c]=nzero; zerolist[nzero++]=c; }
static void remzero(int c){ if(zeropos[c]<0)return; int i=zeropos[c],l=zerolist[--nzero]; zerolist[i]=l; zeropos[l]=i; zeropos[c]=-1; }

static void upd_cell(int c,int oldc,int newc){
    if(oldc==1 && newc!=1) addbad(c);
    if(oldc!=1 && newc==1) rembad(c);
    if(oldc==0 && newc>0) remzero(c);
    if(oldc>0 && newc==0) addzero(c);
}
static void place_piece(int i,int p){
    sol[i]=p;
    for(int j=0;j<PS;j++){int c=pl[p][j]; int o=cnt[c]; cnt[c]=o+1; energy+=wf(o+1)-wf(o); upd_cell(c,o,o+1); clist[c][clenn[c]++]=i;}
}
static void unplace_piece(int i){
    int p=sol[i];
    for(int j=0;j<PS;j++){int c=pl[p][j]; int o=cnt[c]; cnt[c]=o-1; energy+=wf(o-1)-wf(o); upd_cell(c,o,o-1);
        for(int k=0;k<clenn[c];k++) if(clist[c][k]==i){ clist[c][k]=clist[c][--clenn[c]]; break; } }
}
static void move_piece(int i,int pnew){
    int pold=sol[i];
    if(pnew==pold) return;
    /* remove from old */
    for(int j=0;j<PS;j++){int c=pl[pold][j]; int o=cnt[c]; cnt[c]=o-1; energy+=wf(o-1)-wf(o); upd_cell(c,o,o-1);
        for(int k=0;k<clenn[c];k++) if(clist[c][k]==i){ clist[c][k]=clist[c][--clenn[c]]; break; } }
    sol[i]=pnew;
    for(int j=0;j<PS;j++){int c=pl[pnew][j]; int o=cnt[c]; cnt[c]=o+1; energy+=wf(o+1)-wf(o); upd_cell(c,o,o+1); clist[c][clenn[c]++]=i;}
}
static long delta_move(int i,int pnew){
    int pold=sol[i]; if(pnew==pold) return 0;
    long d=0;
    for(int j=0;j<PS;j++){
        int c=pl[pold][j], innew=0;
        for(int k=0;k<PS;k++) if(pl[pnew][k]==c){innew=1;break;}
        if(!innew){ int o=cnt[c]; d+=wf(o-1)-wf(o); }
    }
    for(int j=0;j<PS;j++){
        int c=pl[pnew][j], inold=0;
        for(int k=0;k<PS;k++) if(pl[pold][k]==c){inold=1;break;}
        if(!inold){ int o=cnt[c]; d+=wf(o+1)-wf(o); }
    }
    return d;
}
static void save(const char*fn){
    FILE*f=fopen(fn,"w"); int good=0;
    for(int i=0;i<K;i++){ int p=sol[i]; int ok=1;
        for(int j=0;j<PS;j++) if(cnt[pl[p][j]]!=1){ok=0;break;}
        if(!ok) continue;
        for(int j=0;j<PS;j++) fprintf(f,"%d %d%s",pl[p][j]%N,pl[p][j]/N,j==PS-1?"\n":" ");
        good++;
    }
    fclose(f); fprintf(stderr,"saved %s with %d good pieces\n",fn,good);
}
int main(int argc,char**argv){
    double tlim=argc>1?atof(argv[1]):20.0;
    unsigned seed=argc>2?(unsigned)atoi(argv[2]):1;
    rs^=((unsigned long long)seed*2654435761ULL)|1;
    int Kwant=argc>3?atoi(argv[3]):315;
    clock_t t0=clock();
    gens(); genpl();
    W[0]=1;W[1]=0;for(int i=2;i<16;i++)W[i]=5*(i-1);
    fprintf(stderr,"placements=%d K=%d\n",np,Kwant);
    /* init */
    for(int c=0;c<NC;c++){cnt[c]=0;badpos[c]=-1;zeropos[c]=-1;clenn[c]=0;}
    nbad=0;nzero=0;energy=NC;
    for(int c=0;c<NC;c++){addbad(c);addzero(c);}
    K=Kwant;
    /* random placements spread out */
    for(int i=0;i<K;i++){
        int p=rnd()%np;
        /* find placement whose first cell is uncovered if possible */
        int c=pl[p][0];
        if(cnt[c]>0){ int t=0; while(t<20){int cc=rnd()%NC; if(cnt[cc]==0){p=cl[cc][rnd()%cln[cc]];break;} t++;} }
        place_piece(i,p);
    }
    long bestE=energy; int bestsol[MAXP]; memcpy(bestsol,sol,sizeof(int)*K);
    long iter=0;
    while(1){
        if((iter&1023)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlim) break; }
        iter++;
        if(energy<bestE){ bestE=energy; memcpy(bestsol,sol,sizeof(int)*K);
            if(bestE<=2209-7*K){ break; } }
        int c;
        if(nzero>0 && (nbad==0 || (rnd()&1))) c=zerolist[rnd()%nzero];
        else if(nbad>0) c=badlist[rnd()%nbad];
        else break;
        int i;
        if(cnt[c]==0){ i=rnd()%K; }
        else { i=clist[c][rnd()%clenn[c]]; }
        /* target cell */
        int c2;
        if(cnt[c]==0) c2=c;
        else if(nzero>0) c2=zerolist[rnd()%nzero];
        else c2=rnd()%NC;
        int n=cln[c2];
        long bd=1L<<60; int bp=-1;
        int start=rnd()%n;
        for(int t=0;t<n;t++){
            int p=cl[c2][(start+t)%n];
            long d=delta_move(i,p);
            if(d<bd || (d==bd && (rnd()&1))){ bd=d; bp=p; }
        }
        if(bp>=0) move_piece(i,bp);
    }
    memcpy(sol,bestsol,sizeof(int)*K);
    /* rebuild counts for saving */
    for(int c=0;c<NC;c++){cnt[c]=0;clenn[c]=0;}
    for(int i=0;i<K;i++){int p=sol[i]; for(int j=0;j<PS;j++){int c=pl[p][j];cnt[c]++;clist[c][clenn[c]++]=i;}}
    fprintf(stderr,"bestE=%ld iters=%ld\n",bestE,iter);
    save("mc_tmp.txt");
    return 0;
}
