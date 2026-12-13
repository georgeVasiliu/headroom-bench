#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int PX[7]={0,0,0,0,1,2,2};
static int PY[7]={0,1,2,3,1,0,1};
int nrm[8][7][2]; int nshapes=0;
void normsh(int s[7][2], int out[7][2]){
    int mx=100,my=100;
    for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1];}
    for(int i=0;i<7;i++){out[i][0]=s[i][0]-mx; out[i][1]=s[i][1]-my;}
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
        if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){
            int a=out[i][0],b=out[i][1]; out[i][0]=out[j][0];out[i][1]=out[j][1];out[j][0]=a;out[j][1]=b;}
    }
}
int eq(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
void genshapes(){
    int cur[7][2], tmp[7][2], t2[7][2], out[7][2];
    for(int i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
    for(int r=0;r<4;r++){
        for(int i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
        memcpy(cur,tmp,sizeof(tmp));
        normsh(cur,out); int f=0;
        for(int k=0;k<nshapes;k++)if(eq(nrm[k],out)){f=1;break;}
        if(!f){memcpy(nrm[nshapes],out,sizeof(out));nshapes++;}
        for(int i=0;i<7;i++){t2[i][0]=-cur[i][0];t2[i][1]=cur[i][1];}
        normsh(t2,out); f=0;
        for(int k=0;k<nshapes;k++)if(eq(nrm[k],out)){f=1;break;}
        if(!f){memcpy(nrm[nshapes],out,sizeof(out));nshapes++;}
    }
}
/* generic region packer: W x H rectangle, optional wrap in x */
int W,H,wrapX;
unsigned char used[5000];
int bycell[5000][12]; int bc_n[5000];
int target,F;
long long nodes,nodeLimit;
int bestplaced=0;
/* cylinder test: exact cover */
int dfs_exact(int startIdx,int placed){
    if(++nodes>nodeLimit) return -1;
    int i=startIdx; while(i<W*H&&used[i]) i++;
    if(i>=W*H) return placed;
    int *lst=bycell[i];
    for(int t=0;t<bc_n[i];t++){
        int m=lst[t]; /* store placement id */
        (void)m;
    }
    return 0;
}
/* We'll instead use explicit placement lists */
typedef struct{int cells[7];}Pl;
Pl pl[20000]; int npl=0;
int lst[5000][16]; int ln[5000];
int solstk[5000]; int nstk=0;
int dfs2(int startIdx,int placed){
    if(++nodes>nodeLimit) return -1;
    if(placed>bestplaced) bestplaced=placed;
    int i=startIdx; while(i<W*H&&used[i]) i++;
    if(i>=W*H) return placed;
    for(int t=0;t<ln[i];t++){
        Pl*q=&pl[lst[i][t]];
        int ok=1; for(int k=0;k<7;k++) if(used[q->cells[k]]){ok=0;break;}
        if(!ok) continue;
        for(int k=0;k<7;k++) used[q->cells[k]]=1;
        int r=dfs2(i+1,placed+1);
        if(r<0) return -1;
        for(int k=0;k<7;k++) used[q->cells[k]]=0;
        if(r>=target) return r;
    }
    if(placed < target && (F-1)/7 >= 0){ /* allow hole */
        used[i]=2;
        int r=dfs2(i+1,placed);
        used[i]=0;
        if(r<0) return -1;
        if(r>=target) return r;
    }
    return 0;
}
int main(int argc,char**argv){
    genshapes();
    int mode=atoi(argv[1]);
    W=atoi(argv[2]); H=atoi(argv[3]);
    if(argc>4) nodeLimit=atoll(argv[4]); else nodeLimit=2000000;
    if(mode==2) target=atoi(argv[5]);
    F=W*H;
    /* build placements */
    for(int s=0;s<nshapes;s++){
        int w=0,h=0; for(int k=0;k<7;k++){if(nrm[s][k][0]>w)w=nrm[s][k][0]; if(nrm[s][k][1]>h)h=nrm[s][k][1];}
        w++;h++;
        for(int oy=0;oy+h<=H;oy++)for(int ox=0;ox+(wrapX?0:w)<= (wrapX?W-1:W-1) ;ox++){
            if(!wrapX && ox+w>W) continue;
            if(wrapX && ox>=W) continue;
            Pl*q=&pl[npl];
            for(int k=0;k<7;k++){
                int x=nrm[s][k][0]+ox, y=nrm[s][k][1]+oy;
                if(wrapX) x%=W;
                q->cells[k]=y*W+x;
            }
            /* dedupe: check duplicate cells */
            int dup=0; for(int a=0;a<7;a++)for(int b=a+1;b<7;b++) if(q->cells[a]==q->cells[b]) dup=1;
            if(dup) continue;
            int first=5000; for(int k=0;k<7;k++) if(q->cells[k]<first) first=q->cells[k];
            lst[first][ln[first]++]=npl;
            npl++;
        }
    }
    printf("npl=%d\n",npl);
    memset(used,0,sizeof(used));
    nodes=0;
    int r;
    if(mode==1){
        /* exact cover of region (cylinder or rectangle) */
        nstk=0;
        /* use dfs2 with target = F/7 */
        target=F/7;
        if(F%7) {printf("not multiple of 7\n");return 0;}
        r=dfs2(0,0);
        printf("exact: r=%d nodes=%lld\n",r,nodes);
    } else {
        r=dfs2(0,0);
        printf("maxpack target=%d r=%d best=%d nodes=%lld\n",target,r,bestplaced,nodes);
    }
    return 0;
}
