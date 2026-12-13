#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define CELLS (N*N)
#define NP 7

static int base[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int orient[8][7][2]; static int norient=0;
static int pl[20000][7]; static int npl=0;
static int cstart[CELLS+1]; static int *clist;
static int occ[CELLS];
static int cur_pieces[400]; static int ncur=0;
static int bestG=0; static int bestGset[400];

#define MAXNODE 600000
static int LX[MAXNODE],RX[MAXNODE],UX[MAXNODE],DX[MAXNODE],CX[MAXNODE],SZX[MAXNODE];
static int rowpid[MAXNODE];
static int remcols, ncol;
static int lcell[CELLS];
static int stampcell[CELLS]; static int stampv=0;

static int rb[20000];
static int cursol[600], curn, bestcnt, bestsol[600], bestn;
static long nodes, nodelimit;

static void norm(int p[7][2]){
    int mx=1000,my=1000;
    for(int i=0;i<7;i++){ if(p[i][0]<mx)mx=p[i][0]; if(p[i][1]<my)my=p[i][1]; }
    for(int i=0;i<7;i++){ p[i][0]-=mx; p[i][1]-=my; }
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
      if(p[j][0]<p[i][0]||(p[j][0]==p[i][0]&&p[j][1]<p[i][1])){int a=p[i][0],b=p[i][1];p[i][0]=p[j][0];p[i][1]=p[j][1];p[j][0]=a;p[j][1]=b;}
}
static int same(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static void genorients(){
    int cur[7][2],tmp[7][2]; memcpy(cur,base,sizeof(cur));
    for(int r=0;r<4;r++){
        int nx[7][2]; for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];} memcpy(cur,nx,sizeof(cur));
        for(int refl=0;refl<2;refl++){
            for(int i=0;i<7;i++){tmp[i][0]=refl?-cur[i][0]:cur[i][0];tmp[i][1]=cur[i][1];}
            norm(tmp); int dup=0; for(int k=0;k<norient;k++) if(same(orient[k],tmp))dup=1;
            if(!dup){memcpy(orient[norient],tmp,sizeof(tmp));norient++;}
        }
    }
}
static void cover(int c){
    LX[RX[c]]=LX[c]; RX[LX[c]]=RX[c]; remcols--;
    for(int i=DX[c];i!=c;i=DX[i]) for(int j=RX[i];j!=i;j=RX[j]){UX[DX[j]]=UX[j];DX[UX[j]]=DX[j];SZX[CX[j]]--;}
}
static void uncover(int c){
    for(int i=UX[c];i!=c;i=UX[i]) for(int j=LX[i];j!=i;j=LX[j]){SZX[CX[j]]++;DX[UX[j]]=j;UX[DX[j]]=j;}
    LX[RX[c]]=c; RX[LX[c]]=c; remcols++;
}
static void dlx_build(int ncells,int *gcells,int nplc,int *pids){
    ncol=ncells;
    for(int j=0;j<=ncol;j++){LX[j]=j==0?ncol:j-1;RX[j]=j==ncol?0:j+1;UX[j]=j;DX[j]=j;CX[j]=j;SZX[j]=0;}
    int next=ncol+1;
    for(int k=0;k<nplc;k++){
        int p=pids[k]; int first=next;
        for(int i=0;i<NP;i++){
            int col=lcell[pl[p][i]];
            int id=next++;
            if(id>=MAXNODE){fprintf(stderr,"OVERFLOW\n");exit(2);}
            CX[id]=col; UX[id]=UX[col]; DX[id]=col; DX[UX[col]]=id; UX[col]=id; SZX[col]++;
            if(i==0){rowpid[id]=p;LX[id]=id;RX[id]=id;}
            else {LX[id]=LX[first];RX[id]=first;RX[LX[first]]=id;LX[first]=id;}
        }
    }
    remcols=ncol;
}
static int search_max(void){
    if(++nodes>nodelimit) return -1;
    if(RX[0]==0){ if(curn>bestcnt){bestcnt=curn;bestn=curn;memcpy(bestsol,cursol,curn*sizeof(int));} return 1; }
    if(curn+remcols/7<=bestcnt) return 0;
    int c=-1,mn=1<<30;
    for(int j=RX[0];j!=0;j=RX[j]) if(SZX[j]<mn){mn=SZX[j];c=j;if(mn==0)break;}
    if(mn==0){ cover(c); int r=search_max(); uncover(c); return r; }
    int cnt=0; for(int i=DX[c];i!=c;i=DX[i]) rb[cnt++]=i;
    for(int i=cnt-1;i>0;i--){int j=rand()%(i+1);int t=rb[i];rb[i]=rb[j];rb[j]=t;}
    cover(c);
    for(int k=0;k<cnt;k++){
        int i=rb[k];
        for(int j=RX[i];j!=i;j=RX[j]) cover(CX[j]);
        cursol[curn++]=rowpid[i];
        int r=search_max();
        curn--;
        for(int j=LX[i];j!=i;j=LX[j]) uncover(CX[j]);
        if(r==-1){uncover(c);return -1;}
    }
    uncover(c);
    return 0;
}
static void save(void){
    if(ncur<=bestG) return;
    bestG=ncur; memcpy(bestGset,cur_pieces,ncur*sizeof(int));
    FILE*f=fopen("sol_lns.txt","w");
    for(int k=0;k<ncur;k++){ int p=cur_pieces[k]; for(int i=0;i<NP;i++){int c=pl[p][i]; fprintf(f,"%d %d ",c/N,c%N);} fprintf(f,"\n"); }
    fclose(f);
    fprintf(stderr,"best=%d t=%.1f\n",bestG,(double)clock()/CLOCKS_PER_SEC);
}
static void greedy_fill(unsigned seed){
    srand(seed);
    int nc=CELLS; int gcells[CELLS]; int pids[20000];
    for(int c=0;c<CELLS;c++){gcells[c]=c; lcell[c]=c+1;}
    for(int p=0;p<npl;p++) pids[p]=p;
    dlx_build(nc,gcells,npl,pids);
    ncur=0;
    while(RX[0]!=0){
        int c=-1,mn=1<<30;
        for(int j=RX[0];j!=0;j=RX[j]) if(SZX[j]<mn){mn=SZX[j];c=j;if(mn==0)break;}
        if(mn==0){ cover(c); continue; }
        int cnt=0; for(int i=DX[c];i!=c;i=DX[i]) rb[cnt++]=i;
        int i=rb[rand()%cnt];
        cover(c);
        for(int j=RX[i];j!=i;j=RX[j]) cover(CX[j]);
        cur_pieces[ncur++]=rowpid[i];
    }
    for(int c=0;c<CELLS;c++) occ[c]=-1;
    for(int k=0;k<ncur;k++){int p=cur_pieces[k];for(int t=0;t<NP;t++) occ[pl[p][t]]=k;}
}
static void unplace_k(int k){
    int p=cur_pieces[k]; for(int t=0;t<NP;t++) occ[pl[p][t]]=-1;
    /* swap remove */
    cur_pieces[k]=cur_pieces[--ncur];
    /* fix occ for moved */
    int q=cur_pieces[k]; for(int t=0;t<NP;t++) occ[pl[q][t]]=k;
}
int main(int argc,char**argv){
    double tlimit=atof(argv[1]); unsigned seed=argc>2?(unsigned)atoi(argv[2]):1u;
    genorients();
    for(int o=0;o<norient;o++){
        int mx=0,my=0;
        for(int i=0;i<7;i++){ if(orient[o][i][0]>mx)mx=orient[o][i][0]; if(orient[o][i][1]>my)my=orient[o][i][1]; }
        for(int dx=0;dx+mx<N;dx++) for(int dy=0;dy+my<N;dy++){
            for(int i=0;i<7;i++){int x=dx+orient[o][i][0],y=dy+orient[o][i][1]; pl[npl][i]=x*N+y;}
            npl++;
        }
    }
    int *cnt=calloc(CELLS,sizeof(int));
    for(int p=0;p<npl;p++) for(int i=0;i<NP;i++) cnt[pl[p][i]]++;
    cstart[0]=0; for(int c=0;c<CELLS;c++) cstart[c+1]=cstart[c]+cnt[c];
    clist=malloc(cstart[CELLS]*sizeof(int));
    int *fill=calloc(CELLS,sizeof(int));
    for(int p=0;p<npl;p++) for(int i=0;i<NP;i++){int c=pl[p][i];clist[cstart[c]+fill[c]++]=p;}
    free(cnt);free(fill);
    double t0=(double)clock()/CLOCKS_PER_SEC;
    /* initial greedy restarts */
    int bestinit=0; int bestinitset[400];
    for(int r=0;r<40;r++){
        greedy_fill(seed+r*7919u);
        if(ncur>bestinit){bestinit=ncur;memcpy(bestinitset,cur_pieces,ncur*sizeof(int));}
    }
    /* set to best init */
    for(int c=0;c<CELLS;c++) occ[c]=-1;
    ncur=bestinit; memcpy(cur_pieces,bestinitset,ncur*sizeof(int));
    for(int k=0;k<ncur;k++){int p=cur_pieces[k];for(int t=0;t<NP;t++) occ[pl[p][t]]=k;}
    save();
    fprintf(stderr,"init=%d t=%.1f\n",ncur,(double)clock()/CLOCKS_PER_SEC-t0);
    srand(seed*12345u+7);
    int *cand=malloc(sizeof(int)*npl);
    int *gcells=malloc(sizeof(int)*CELLS);
    int *pmark=malloc(sizeof(int)*npl); for(int i=0;i<npl;i++) pmark[i]=0;
    int *cmark=malloc(sizeof(int)*npl); for(int i=0;i<npl;i++) cmark[i]=0;
    int pstamp=0, cstamp=0;
    long iter=0;
    while(1){
        if(((iter&15)==0) && (double)clock()/CLOCKS_PER_SEC-t0>tlimit) break;
        iter++;
        int rr=3+rand()%7;
        int cx=rand()%N, cy=rand()%N;
        int x0=cx-rr, x1=cx+rr, y0=cy-rr, y1=cy+rr;
        if(x0<0)x0=0; if(y0<0)y0=0; if(x1>N-1)x1=N-1; if(y1>N-1)y1=N-1;
        pstamp++;
        int oldcnt=0;
        for(int x=x0;x<=x1;x++) for(int y=y0;y<=y1;y++){
            int k=occ[x*N+y];
            if(k>=0){ int p=cur_pieces[k]; if(pmark[p]!=pstamp){ pmark[p]=pstamp; oldcnt++; } }
        }
        if(oldcnt==0) continue;
        /* remove */
        for(int c=0;c<CELLS;c++) occ[c]=-1;
        int nn=0;
        for(int k=0;k<ncur;k++){ int p=cur_pieces[k]; if(pmark[p]==pstamp) continue; cur_pieces[nn++]=p; }
        ncur=nn;
        for(int k=0;k<ncur;k++){ int p=cur_pieces[k]; for(int t=0;t<NP;t++) occ[pl[p][t]]=k; }
        /* candidates */
        cstamp++; int ncand=0;
        for(int x=x0;x<=x1;x++) for(int y=y0;y<=y1;y++){
            int c=x*N+y;
            for(int k=cstart[c];k<cstart[c+1];k++){
                int p=clist[k];
                if(cmark[p]==cstamp) continue;
                cmark[p]=cstamp;
                int ok=1;
                for(int t=0;t<NP;t++) if(occ[pl[p][t]]>=0){ ok=0; break; }
                if(ok) cand[ncand++]=p;
            }
        }
        if(ncand==0) continue;
        stampcell[0]++; /* use stampv */
        stampv++;
        int ng=0;
        for(int k=0;k<ncand;k++){ int p=cand[k]; for(int t=0;t<NP;t++){ int c=pl[p][t]; if(stampcell[c]!=stampv){ stampcell[c]=stampv; lcell[c]=++ng; gcells[ng-1]=c; } } }
        dlx_build(ng,gcells,ncand,cand);
        curn=0; bestn=0; bestcnt=oldcnt-1;
        nodes=0; nodelimit=2000+rand()%8000;
        search_max();
        if(bestn>=oldcnt && bestn>0){
            for(int k=0;k<bestn;k++){ int p=bestsol[k]; cur_pieces[ncur]=p; for(int t=0;t<NP;t++) occ[pl[p][t]]=ncur; ncur++; }
            save();
        }
    }
    fprintf(stderr,"done iter=%ld best=%d\n",iter,bestG);
    return 0;
}
