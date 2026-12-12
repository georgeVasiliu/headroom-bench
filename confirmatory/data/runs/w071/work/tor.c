#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* torus tiling test: for W,H with 7|W*H, is the WxH torus tileable? */
int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int shapes[8][7][2]; int nsh=0;
int W,H;
int pl[4000][7]; int np=0;
int cs[400], cl[400*8];
int grid[400];
int sol[100]; int nsol=0;
long nodes=0, nodelimit=2000000;

int cmpc(const void*a,const void*b){const int*x=a,*y=b; if(x[0]!=y[0])return x[0]-y[0]; return x[1]-y[1];}
void addshape(int c[7][2]){
    int t[7][2]; for(int i=0;i<7;i++){t[i][0]=c[i][0];t[i][1]=c[i][1];}
    qsort(t,7,sizeof(t[0]),cmpc);
    int mx=t[0][0],my=t[0][1];
    for(int i=1;i<7;i++){if(t[i][0]<mx)mx=t[i][0]; if(t[i][1]<my)my=t[i][1];}
    for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
    for(int s=0;s<nsh;s++){int eq=1; for(int i=0;i<7;i++) if(shapes[s][i][0]!=t[i][0]||shapes[s][i][1]!=t[i][1]){eq=0;break;} if(eq)return;}
    for(int i=0;i<7;i++){shapes[nsh][i][0]=t[i][0];shapes[nsh][i][1]=t[i][1];}
    nsh++;
}
void genshapes(){
    int cur[7][2]; memcpy(cur,base,sizeof(base));
    for(int r=0;r<4;r++){
        for(int m=0;m<2;m++){ int c[7][2]; for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1]; if(m)x=-x; c[i][0]=x;c[i][1]=y;} addshape(c);}
        int nx[7][2]; for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];} memcpy(cur,nx,sizeof(nx));
    }
}
int eq7(int*a,int*b){for(int i=0;i<7;i++) if(a[i]!=b[i])return 0; return 1;}
void genplacements(){
    np=0;
    for(int s=0;s<nsh;s++) for(int dx=0;dx<W;dx++) for(int dy=0;dy<H;dy++){
        int cells[7];
        for(int i=0;i<7;i++) cells[i]=((shapes[s][i][1]+dy)%H)*W + ((shapes[s][i][0]+dx)%W);
        int srt[7]; memcpy(srt,cells,sizeof(cells));
        for(int i=0;i<6;i++)for(int j=i+1;j<7;j++) if(srt[j]<srt[i]){int t=srt[i];srt[i]=srt[j];srt[j]=t;}
        int dup=0; for(int q=0;q<np;q++) if(eq7(pl[q],srt)){dup=1;break;}
        if(!dup){ memcpy(pl[np],srt,sizeof(srt)); np++; }
    }
    memset(cs,0,sizeof(cs));
    for(int p=0;p<np;p++) for(int j=0;j<7;j++) cs[pl[p][j]+1]++;
    for(int i=0;i<W*H;i++) cs[i+1]+=cs[i];
    int f[400]; memset(f,0,sizeof(f));
    for(int p=0;p<np;p++) for(int j=0;j<7;j++){int c=pl[p][j]; cl[cs[c]+f[c]++]=p;}
}
int dfs(int left){
    if(left==0) return 1;
    if(++nodes>nodelimit) return 0;
    int c=-1;
    for(int i=0;i<W*H;i++) if(!grid[i]){c=i;break;}
    if(c<0) return left==0;
    for(int k=cs[c];k<cs[c+1];k++){
        int p=cl[k]; int ok=1;
        for(int j=0;j<7;j++) if(grid[pl[p][j]]){ok=0;break;}
        if(!ok) continue;
        for(int j=0;j<7;j++) grid[pl[p][j]]=1;
        sol[nsol++]=p;
        if(dfs(left-7)) return 1;
        nsol--;
        for(int j=0;j<7;j++) grid[pl[p][j]]=0;
    }
    return 0;
}
int main(int argc,char**argv){
    int maxw=argc>1?atoi(argv[1]):12;
    genshapes();
    for(W=1;W<=maxw;W++) for(H=W;H<=maxw;H++){
        if((W*H)%7) continue;
        genplacements();
        memset(grid,0,sizeof(grid)); nsol=0; nodes=0;
        int ok=dfs(W*H);
        if(ok){
            printf("TORUS %dx%d YES np=%d pieces=%d\n",W,H,np,nsol);
            for(int i=0;i<nsol;i++){ printf("  "); for(int j=0;j<7;j++) printf("%d,%d ",pl[sol[i]][j]%W,pl[sol[i]][j]/W); printf("\n"); }
        } else printf("TORUS %dx%d no np=%d nodes=%ld\n",W,H,np,nodes);
        fflush(stdout);
    }
    return 0;
}
