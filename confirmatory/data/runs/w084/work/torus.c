#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int W,H,NC,TOR;
static int L[200000],R[200000],U[200000],D[200000],COL[200000],SZ[2100];
static int root; static int sol[4000]; static int nsol; static int found;
static int rowstart[20000], rowcell[20000][7], nrows=0;

static void cover(int c){
  L[R[c]]=L[c]; R[L[c]]=R[c];
  for(int i=D[c];i!=c;i=D[i]) for(int j=R[i];j!=i;j=R[j]){ U[D[j]]=U[j]; D[U[j]]=D[j]; SZ[COL[j]]--; }
}
static void uncover(int c){
  for(int i=U[c];i!=c;i=U[i]) for(int j=L[i];j!=i;j=L[j]){ U[D[j]]=j; D[U[j]]=j; SZ[COL[j]]++; }
  L[R[c]]=c; R[L[c]]=c;
}
static void solve(void){
  if(found) return;
  if(R[root]==root){ found=1; return; }
  int c=-1,bs=1<<30;
  for(int j=R[root];j!=root;j=R[j]) if(SZ[j]<bs){bs=SZ[j];c=j; if(bs<=1)break;}
  if(c<0||bs==0) return;
  cover(c);
  for(int r=D[c];r!=c;r=D[r]){
    for(int j=R[r];j!=r;j=R[j]) cover(COL[j]);
    sol[nsol++]=r;
    solve();
    if(found) return;
    nsol--;
    for(int j=L[r];j!=r;j=L[j]) uncover(COL[j]);
  }
  uncover(c);
}

int main(int argc,char**argv){
  W=atoi(argv[1]); H=atoi(argv[2]); NC=W*H; TOR=(argc>4)?1:0;
  if(NC%7){ printf("area not divisible\n"); return 2; }
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int shapes[8][7][2]; int nshapes=0;
  int cur[7][2], tmp[7][2];
  for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int rot=0;rot<4;rot++){
    for(int mir=0;mir<2;mir++){
      for(int i=0;i<7;i++){ tmp[i][0]= mir? -cur[i][0] : cur[i][0]; tmp[i][1]=cur[i][1]; }
      int mx=999,my=999;
      for(int i=0;i<7;i++){ if(tmp[i][0]<mx)mx=tmp[i][0]; if(tmp[i][1]<my)my=tmp[i][1]; }
      int norm[7][2];
      for(int i=0;i<7;i++){ norm[i][0]=tmp[i][0]-mx; norm[i][1]=tmp[i][1]-my; }
      for(int a=0;a<7;a++)for(int b=a+1;b<7;b++){
        if(norm[b][0]<norm[a][0]||(norm[b][0]==norm[a][0]&&norm[b][1]<norm[a][1])){
          int t=norm[a][0];norm[a][0]=norm[b][0];norm[b][0]=t;
          t=norm[a][1];norm[a][1]=norm[b][1];norm[b][1]=t;}
      }
      int dup=0;
      for(int s=0;s<nshapes;s++){int eq=1;for(int i=0;i<7;i++) if(shapes[s][i][0]!=norm[i][0]||shapes[s][i][1]!=norm[i][1]){eq=0;break;} if(eq){dup=1;break;}}
      if(!dup){ for(int i=0;i<7;i++){shapes[nshapes][i][0]=norm[i][0];shapes[nshapes][i][1]=norm[i][1];} nshapes++; }
    }
    for(int i=0;i<7;i++){ tmp[i][0]=cur[i][1]; tmp[i][1]=-cur[i][0]; }
    for(int i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
  }
  for(int i=0;i<NC;i++){L[i]=i-1;R[i]=i+1;U[i]=i;D[i]=i;SZ[i]=0;COL[i]=i;}
  L[0]=NC;R[NC-1]=NC;R[NC]=0;L[NC]=NC-1;root=NC;U[NC]=D[NC]=NC;
  int nn=NC+1;
  for(int s=0;s<nshapes;s++){
    int maxx=0,maxy=0;
    for(int i=0;i<7;i++){if(shapes[s][i][0]>maxx)maxx=shapes[s][i][0];if(shapes[s][i][1]>maxy)maxy=shapes[s][i][1];}
    if(!TOR && (maxx>=W||maxy>=H)) continue;
    int DX = TOR? W : W-maxx, DY = TOR? H : H-maxy;
    for(int dy=0;dy<DY;dy++)for(int dx=0;dx<DX;dx++){
      int ok=1;
      for(int i=0;i<7;i++){
        int x=(shapes[s][i][0]+dx)%W, y=(shapes[s][i][1]+dy)%H;
        rowcell[nrows][i]=y*W+x;
      }
      if(TOR){ for(int i=0;i<7&&ok;i++)for(int j=i+1;j<7;j++) if(rowcell[nrows][i]==rowcell[nrows][j]){ok=0;break;} }
      if(!ok) continue;
      int first=nn;
      for(int i=0;i<7;i++){
        int c=rowcell[nrows][i]; int nd=nn++;
        COL[nd]=c; SZ[c]++; U[nd]=U[c]; D[nd]=c; D[U[c]]=nd; U[c]=nd;
        if(i==0){L[nd]=nd;R[nd]=nd;} else {L[nd]=L[first];R[nd]=first;R[L[first]]=nd;L[first]=nd;}
      }
      nrows++;
    }
  }
  found=0;nsol=0;
  solve();
  if(!found){ printf("%dx%d IMPOSSIBLE\n",W,H); return 1; }
  printf("%dx%d OK pieces=%d\n",W,H,nsol);
  if(argc>3){
    char g[100][100];
    memset(g,'.',sizeof(g));
    for(int i=0;i<nsol;i++) for(int j=0;j<7;j++){ int c=rowcell[sol[i]][j]; g[c/W][c%W]='A'+(i%26); }
    for(int y=0;y<H;y++){ for(int x=0;x<W;x++) putchar(g[y][x]); putchar('\n'); }
  }
  return 0;
}
