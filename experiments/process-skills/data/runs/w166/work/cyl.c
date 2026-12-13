#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NP 7
static int W=7,H=7;
static int base[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int orient[8][7][2]; static int norient=0;
static int ncols,nrows;
static int *L,*R,*U,*D,*C,*SZ;
static long nodes,maxnodes; static int found=0;
static int (*pl)[7]; static int npl=0;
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
    L[R[c]]=L[c]; R[L[c]]=R[c];
    for(int i=D[c];i!=c;i=D[i]) for(int j=R[i];j!=i;j=R[j]){U[D[j]]=U[j];D[U[j]]=D[j];SZ[C[j]]--;}
}
static void uncover(int c){
    for(int i=U[c];i!=c;i=U[i]) for(int j=L[i];j!=i;j=L[j]){SZ[C[j]]++;D[U[j]]=j;U[D[j]]=j;}
    L[R[c]]=c; R[L[c]]=c;
}
static int search(int depth){
    if(++nodes>maxnodes) return -1;
    if(R[0]==0){found=1;return 1;}
    int c=-1,mn=1<<30;
    for(int j=R[0];j!=0;j=R[j]) if(SZ[j]<mn){mn=SZ[j];c=j;if(!mn)break;}
    if(mn==0) return 0;
    cover(c);
    for(int i=D[c];i!=c;i=D[i]){
        for(int j=R[i];j!=i;j=R[j]) cover(C[j]);
        int r=search(depth+1);
        for(int j=L[i];j!=i;j=L[j]) uncover(C[j]);
        if(r!=0){uncover(c);return r;}
    }
    uncover(c); return 0;
}
int main(int argc,char**argv){
    W=atoi(argv[1]);H=atoi(argv[2]); maxnodes=atol(argv[3]);
    genorients();
    pl=malloc(sizeof(int)*7*200000);
    /* dedupe placements via hash set on sorted cells */
    for(int o=0;o<norient;o++)
      for(int dx=0;dx<W;dx++) for(int dy=0;dy<H;dy++){
        int ok=1; int cells[7];
        for(int i=0;i<7;i++){
            int y=dy+orient[o][i][1]; int x=((dx+orient[o][i][0])%W+W)%W;
            if(y>=H){ok=0;break;}
            cells[i]=x*H+y;
        }
        if(!ok) continue;
        /* sort cells */
        for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(cells[j]<cells[i]){int t=cells[i];cells[i]=cells[j];cells[j]=t;}
        int dup=0;
        for(int p=0;p<npl;p++){ int eq=1; for(int i=0;i<7;i++) if(pl[p][i]!=cells[i]){eq=0;break;} if(eq){dup=1;break;} }
        if(dup) continue;
        for(int i=0;i<7;i++) pl[npl][i]=cells[i];
        npl++;
      }
    nrows=npl; ncols=W*H;
    int nn=ncols+1+nrows*NP+10;
    L=malloc(nn*4);R=malloc(nn*4);U=malloc(nn*4);D=malloc(nn*4);C=malloc(nn*4);SZ=malloc(nn*4);
    for(int j=0;j<=ncols;j++){L[j]=j==0?ncols:j-1;R[j]=j==ncols?0:j+1;U[j]=j;D[j]=j;C[j]=j;SZ[j]=0;}
    int next=ncols+1;
    for(int r=0;r<nrows;r++){
        int first=next;
        for(int i=0;i<NP;i++){
            int id=next++; int col=pl[r][i]+1; C[id]=col;
            U[id]=U[col];D[id]=col;D[U[col]]=id;U[col]=id;SZ[col]++;
            if(i==0){L[id]=id;R[id]=id;} else {L[id]=L[first];R[id]=first;R[L[first]]=id;L[first]=id;}
        }
    }
    double t0=(double)clock()/CLOCKS_PER_SEC;
    int r=search(0);
    printf("cyl %dx%d npl=%d -> %s nodes=%ld t=%.2f\n",W,H,npl, r==1?"TILED":(r==-1?"LIMIT":"NOTILE"),nodes,(double)clock()/CLOCKS_PER_SEC-t0);
    return 0;
}
