#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define PS 7
#define N 47
static int shapes[8][PS][2]; static int nshapes=0;
static void norm(int s[PS][2],int o[PS][2]){int mx=99,my=99,i;for(i=0;i<PS;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}for(i=0;i<PS;i++){o[i][0]=s[i][0]-mx;o[i][1]=s[i][1]-my;}}
static int same(int a[PS][2],int b[PS][2]){int ca[PS],cb[PS],i,j,t;for(i=0;i<PS;i++){ca[i]=a[i][0]*100+a[i][1];cb[i]=b[i][0]*100+b[i][1];}for(i=0;i<PS;i++)for(j=i+1;j<PS;j++){if(ca[j]<ca[i]){t=ca[i];ca[i]=ca[j];ca[j]=t;}if(cb[j]<cb[i]){t=cb[i];cb[i]=cb[j];cb[j]=t;}}for(i=0;i<PS;i++)if(ca[i]!=cb[i])return 0;return 1;}
static void addshape(int s[PS][2]){int o[PS][2],i;norm(s,o);for(i=0;i<nshapes;i++)if(same(shapes[i],o))return;for(i=0;i<PS;i++){shapes[nshapes][i][0]=o[i][0];shapes[nshapes][i][1]=o[i][1];}nshapes++;}
static void gens(void){int b[PS][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};int c[PS][2],t[PS][2],m[PS][2],i,r;for(i=0;i<PS;i++){c[i][0]=b[i][0];c[i][1]=b[i][1];}for(r=0;r<4;r++){for(i=0;i<PS;i++){t[i][0]=c[i][1];t[i][1]=-c[i][0];}for(i=0;i<PS;i++){c[i][0]=t[i][0];c[i][1]=t[i][1];}addshape(c);for(i=0;i<PS;i++){m[i][0]=-c[i][0];m[i][1]=c[i][1];}addshape(m);}}

/* region: define L-shape by mask */
static int isL(int x,int y){ return (x>=42 && y<=41) || (y>=42); }
static int cellidx[N][N];
static int ncell;
/* DLX */
#define MAXNODE 200000
static int L_[MAXNODE],R_[MAXNODE],U_[MAXNODE],D_[MAXNODE],C_[MAXNODE],S_[MAXNODE],ROW_[MAXNODE];
static int nodecnt;
static int solrows[200],nsolrows;
static int budget;
static long nodes; static clock_t T0; static double TLIM=60;
static int bestfound=0;
static int solsave[200];
static int covercount;
static void init_dlx(int ncol){
    nodecnt=ncol;
    for(int i=0;i<=ncol;i++){L_[i]=i-1;R_[i]=i+1;U_[i]=i;D_[i]=i;S_[i]=0;C_[i]=i;}
    L_[0]=ncol;R_[ncol]=0;
}
static int addrow(int cols[PS],int rowid){
    int first=nodecnt;
    for(int j=0;j<PS;j++){
        int c=cols[j]+1; /* column headers start at 1 */
        int n=nodecnt++;
        C_[n]=c; ROW_[n]=rowid;
        U_[n]=U_[c];D_[n]=c;D_[U_[c]]=n;U_[c]=n;S_[c]++;
        if(j==0){L_[n]=n;R_[n]=n;}
        else {L_[n]=L_[first];R_[n]=first;R_[L_[first]]=n;L_[first]=n;}
    }
    return first;
}
static void cover(int c){
    for(int i=D_[c];i!=c;i=D_[i]) for(int j=R_[i];j!=i;j=R_[j]){ U_[D_[j]]=U_[j];D_[U_[j]]=D_[j];S_[C_[j]]--; }
    L_[R_[c]]=L_[c];R_[L_[c]]=R_[c];
}
static void uncover(int c){
    for(int i=U_[c];i!=c;i=U_[i]) for(int j=L_[i];j!=i;j=L_[j]){ S_[C_[j]]++;U_[D_[j]]=j;D_[U_[j]]=j; }
    L_[R_[c]]=c;R_[L_[c]]=c;
}
static int search(int holes){
    if((++nodes & 4095)==0){ if((double)(clock()-T0)/CLOCKS_PER_SEC>TLIM){ printf("TIMEOUT nodes=%ld\n",nodes); exit(2);} }

    if(R_[0]==0){ return 1; }
    int c=R_[0],best=1000000;
    for(int j=R_[0];j!=0;j=R_[j]) if(S_[j]<best){best=S_[j];c=j; if(best==0)break;}
    if(best==0){
        if(holes==0) return 0;
        cover(c);
        int r=search(holes-1);
        uncover(c);
        return r;
    }
    cover(c);
    for(int i=D_[c];i!=c;i=D_[i]){
        int j;
        for(j=R_[i];j!=i;j=R_[j]) cover(C_[j]);
        solrows[nsolrows++]=ROW_[i];
        if(search(holes)) return 1;
        nsolrows--;
        for(j=L_[i];j!=i;j=L_[j]) uncover(C_[j]);
    }
    uncover(c);
    if(holes>0){
        cover(c);
        int r=search(holes-1);
        uncover(c);
        if(r) return 1;
    }
    return 0;
}
static int placements[6000][PS];
static int plx[6000][PS],ply[6000][PS];
static int npl;
int main(int argc,char**argv){
    budget=argc>1?atoi(argv[1]):4;
    if(argc>2) TLIM=atof(argv[2]);
    T0=clock();
    gens();
    ncell=0;
    for(int y=0;y<N;y++)for(int x=0;x<N;x++) if(isL(x,y)) cellidx[y][x]=ncell++; else cellidx[y][x]=-1;
    fprintf(stderr,"L cells=%d\n",ncell);
    npl=0;
    for(int s=0;s<nshapes;s++)for(int dx=0;dx<N;dx++)for(int dy=0;dy<N;dy++){
        int cols[PS],ok=1;
        for(int i=0;i<PS;i++){int x=shapes[s][i][0]+dx,y=shapes[s][i][1]+dy;
            if(x<0||x>=N||y<0||y>=N||!isL(x,y)){ok=0;break;} cols[i]=cellidx[y][x];}
        if(!ok)continue;
        for(int i=0;i<PS;i++){placements[npl][i]=cols[i];plx[npl][i]=shapes[s][i][0]+dx;ply[npl][i]=shapes[s][i][1]+dy;}
        npl++;
    }
    fprintf(stderr,"placements=%d\n",npl);
    init_dlx(ncell);
    for(int p=0;p<npl;p++) addrow(placements[p],p);
    int r=search(budget);
    printf("result=%d pieces=%d holes=%d\n",r,nsolrows,ncell-7*nsolrows);
    if(r){
        FILE*f=fopen("lshape_sol.txt","w");
        int used[PS];
        for(int i=0;i<nsolrows;i++){int p=solrows[i];
            for(int j=0;j<PS;j++) fprintf(f,"%d %d%s",plx[p][j],ply[p][j],j==PS-1?"\n":" ");}
        fclose(f);
    }
    return 0;
}
