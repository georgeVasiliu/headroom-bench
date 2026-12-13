#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 16000

int sh[8][7][2]; int NS=0;
int np=0;
int pc[MAXP][7];
int cellpl[NC][64]; int celln[NC];

int blocked[MAXP];
int cnt[NC];
unsigned char occ[NC];
unsigned char hole[NC];
int sol[MAXP]; int nsol=0;
int holesleft;
long long nodes=0;
long long LIMIT=2000000000LL;

unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }

void normshape(int cells[7][2], int out[7][2]){
    int mx=1000,my=1000,i;
    for(i=0;i<7;i++){ if(cells[i][0]<mx)mx=cells[i][0]; if(cells[i][1]<my)my=cells[i][1]; }
    int tmp[7][2];
    for(i=0;i<7;i++){ tmp[i][0]=cells[i][0]-mx; tmp[i][1]=cells[i][1]-my; }
    for(int a=0;a<7;a++)for(int b=a+1;b<7;b++)
        if(tmp[b][0]<tmp[a][0]||(tmp[b][0]==tmp[a][0]&&tmp[b][1]<tmp[a][1])){
            int t0=tmp[a][0],t1=tmp[a][1]; tmp[a][0]=tmp[b][0];tmp[a][1]=tmp[b][1];tmp[b][0]=t0;tmp[b][1]=t1; }
    for(i=0;i<7;i++){out[i][0]=tmp[i][0];out[i][1]=tmp[i][1];}
}
int same(int a[7][2],int b[7][2]){ for(int i=0;i<7;i++) if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1]) return 0; return 1;}
void buildshapes(){
    int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cur[7][2],tmp[7][2];
    for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
    int cand[8][7][2]; int ncand=0;
    for(int r=0;r<4;r++){
        for(int i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
        for(int i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
        int a[7][2]; normshape(cur,a);
        int dup=0; for(int k=0;k<ncand;k++) if(same(cand[k],a)) dup=1;
        if(!dup){ for(int i=0;i<7;i++){cand[ncand][i][0]=a[i][0];cand[ncand][i][1]=a[i][1];} ncand++; }
        int mir[7][2];
        for(int i=0;i<7;i++){mir[i][0]=-cur[i][0];mir[i][1]=cur[i][1];}
        normshape(mir,a);
        dup=0; for(int k=0;k<ncand;k++) if(same(cand[k],a)) dup=1;
        if(!dup){ for(int i=0;i<7;i++){cand[ncand][i][0]=a[i][0];cand[ncand][i][1]=a[i][1];} ncand++; }
    }
    NS=ncand;
    for(int k=0;k<ncand;k++) for(int i=0;i<7;i++){sh[k][i][0]=cand[k][i][0]; sh[k][i][1]=cand[k][i][1];}
}
void buildplacements(){
    for(int c=0;c<NC;c++) celln[c]=0;
    np=0;
    for(int s=0;s<NS;s++){
        int w=0,h=0;
        for(int i=0;i<7;i++){ if(sh[s][i][0]>w)w=sh[s][i][0]; if(sh[s][i][1]>h)h=sh[s][i][1]; }
        w++;h++;
        for(int ox=0;ox+w<=N;ox++) for(int oy=0;oy+h<=N;oy++){
            int p=np;
            for(int i=0;i<7;i++) pc[p][i]=(sh[s][i][0]+ox)*N+(sh[s][i][1]+oy);
            for(int i=0;i<7;i++){ int c=pc[p][i]; cellpl[c][celln[c]++]=p; }
            np++;
        }
    }
}
static inline void place(int p){
    for(int i=0;i<7;i++){ int c=pc[p][i]; occ[c]=1;
        int *cp=cellpl[c]; int cn=celln[c];
        for(int k=0;k<cn;k++){ int q=cp[k]; if(blocked[q]++==0){ int *cq=pc[q]; for(int t=0;t<7;t++) cnt[cq[t]]--; } } }
}
static inline void unplace(int p){
    for(int i=0;i<7;i++){ int c=pc[p][i]; occ[c]=0;
        int *cp=cellpl[c]; int cn=celln[c];
        for(int k=0;k<cn;k++){ int q=cp[k]; if(--blocked[q]==0){ int *cq=pc[q]; for(int t=0;t<7;t++) cnt[cq[t]]++; } } }
}
int candbuf[64];
int search(int hl){
    nodes++;
    if((nodes&0xFFFFF)==0 && nodes>LIMIT) return -1;
    int best=-1,bc=1000000;
    for(int c=0;c<NC;c++){
        if(occ[c]||hole[c]) continue;
        int v=cnt[c];
        if(v<bc){ bc=v; best=c; if(v==0) break; }
    }
    if(best<0) return 1;
    if(bc==0){
        if(hl>0){ hole[best]=1; int r=search(hl-1); if(r) return r; hole[best]=0; }
        return 0;
    }
    int nc=0;
    int *cp=cellpl[best]; int cn=celln[best];
    for(int k=0;k<cn;k++){ int q=cp[k]; if(blocked[q]==0) candbuf[nc++]=q; }
    // shuffle candidates
    for(int i=nc-1;i>0;i--){ int j=rnd()%(i+1); int t=candbuf[i];candbuf[i]=candbuf[j];candbuf[j]=t; }
    for(int i=0;i<nc;i++){
        int q=candbuf[i];
        sol[nsol++]=q; place(q);
        int r=search(hl);
        if(r) return r;
        unplace(q); nsol--;
        if(r==-1) return -1;
    }
    if(hl>0){ hole[best]=1; int r=search(hl-1); if(r) return r; hole[best]=0; }
    return 0;
}
int main(int argc,char**argv){
    int H=argc>1?atoi(argv[1]):11;
    double TL=argc>2?atof(argv[2]):30.0;
    rs=argc>3?strtoull(argv[3],0,10):88172645463325252ULL;
    buildshapes(); buildplacements();
    fprintf(stderr,"np=%d NS=%d H=%d\n",np,NS,H);
    memset(blocked,0,sizeof(blocked));
    for(int c=0;c<NC;c++){ cnt[c]=celln[c]; occ[c]=0; hole[c]=0; }
    nsol=0;
    clock_t t0=clock();
    int r=search(H);
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    fprintf(stderr,"r=%d nsol=%d nodes=%lld time=%.2f\n",r,nsol,nodes,el);
    if(r==1){
        FILE*f=fopen("sol_exact.txt","w");
        for(int i=0;i<nsol;i++){ int p=sol[i]; for(int t=0;t<7;t++) fprintf(f,"%d %d ",pc[p][t]/N,pc[p][t]%N); fprintf(f,"\n"); }
        fclose(f);
        printf("FOUND %d\n",nsol);
    } else printf("NONE %d\n",r);
    return 0;
}
