#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define W 47
#define H 47
#define N (W*H)
static int shapes[8][7][2]; static int ns;
static int (*pl)[7];
static int npl;
static int cap;

static void genshapes(void){
    int base[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int seen[8][7][2]; int nseen=0;
    for(int refl=0;refl<2;refl++)for(int rot=0;rot<4;rot++){
        int p[7][2];
        for(int i=0;i<7;i++){ int x=base[i][0],y=base[i][1]; if(refl)x=-x;
            for(int r=0;r<rot;r++){int nx=y,ny=-x;x=nx;y=ny;} p[i][0]=x;p[i][1]=y; }
        int mx=1000,my=1000;
        for(int i=0;i<7;i++){if(p[i][0]<mx)mx=p[i][0];if(p[i][1]<my)my=p[i][1];}
        for(int i=0;i<7;i++){p[i][0]-=mx;p[i][1]-=my;}
        for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
            if(p[j][0]<p[i][0]||(p[j][0]==p[i][0]&&p[j][1]<p[i][1])){
                int t=p[i][0];p[i][0]=p[j][0];p[j][0]=t;t=p[i][1];p[i][1]=p[j][1];p[j][1]=t;}
        int dup=0;
        for(int k=0;k<nseen;k++){int same=1;
            for(int i=0;i<7;i++) if(seen[k][i][0]!=p[i][0]||seen[k][i][1]!=p[i][1]){same=0;break;}
            if(same){dup=1;break;}}
        if(!dup){for(int i=0;i<7;i++){seen[nseen][i][0]=p[i][0];seen[nseen][i][1]=p[i][1];}nseen++;}
    }
    ns=nseen;
    for(int k=0;k<ns;k++)for(int i=0;i<7;i++){shapes[k][i][0]=seen[k][i][0];shapes[k][i][1]=seen[k][i][1];}
}

int main(int argc,char**argv){
    genshapes();
    cap=20000; pl=malloc(sizeof(int)*7*cap);
    npl=0;
    for(int s=0;s<ns;s++){
        int mw=0,mh=0;
        for(int i=0;i<7;i++){ if(shapes[s][i][0]>mw)mw=shapes[s][i][0]; if(shapes[s][i][1]>mh)mh=shapes[s][i][1]; }
        for(int y=0;y+mh<H;y++)for(int x=0;x+mw<W;x++){
            for(int i=0;i<7;i++) pl[npl][i]=(y+shapes[s][i][1])*W + (x+shapes[s][i][0]);
            npl++;
        }
    }
    fprintf(stderr,"placements=%d\n",npl);
    double *y=calloc(N,sizeof(double));
    for(int i=0;i<N;i++) y[i]=1.0/7.0;
    double bestBound=1e18;
    int iters = argc>1?atoi(argv[1]):4000;
    double step=0.02;
    for(int it=0;it<iters;it++){
        double L=0;
        for(int i=0;i<N;i++) L+=y[i];
        static int viol[N];
        memset(viol,0,sizeof(int)*N);
        int nv=0;
        for(int p=0;p<npl;p++){
            double s=0;
            for(int j=0;j<7;j++) s+=y[pl[p][j]];
            if(s<1.0){ L += (1.0-s); nv++;
                for(int j=0;j<7;j++) viol[pl[p][j]]++; }
        }
        if(L<bestBound){ bestBound=L; }
        if((it%500)==0) fprintf(stderr,"it=%d L=%.4f best=%.4f nv=%d\n",it,L,bestBound,nv);
        /* subgradient: dL/dy_c = 1 - viol[c] */
        double norm=0;
        for(int i=0;i<N;i++){ double g=1.0-viol[i]; norm+=g*g; }
        norm=sqrt(norm); if(norm<1e-12) norm=1;
        double st=step/(1.0+it*0.002);
        for(int i=0;i<N;i++){ double g=1.0-viol[i]; y[i]-= st*g/norm*N/7.0*0.01; if(y[i]<0) y[i]=0; }
    }
    printf("BOUND %.4f\n",bestBound);
    return 0;
}
