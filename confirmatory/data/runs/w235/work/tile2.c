#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXC 3000
#define MAXP 40000

int W,H,HOLES;
int nc;
int PX[7]={0,0,0,0,1,2,2};
int PY[7]={0,1,2,3,1,0,1};

int ors[8][7][2]; int nors=0;

void addor(int pts[7][2]){
  // normalize
  int mx=99,my=99,i,j;
  for(i=0;i<7;i++){if(pts[i][0]<mx)mx=pts[i][0];if(pts[i][1]<my)my=pts[i][1];}
  int t[7][2];
  for(i=0;i<7;i++){t[i][0]=pts[i][0]-mx;t[i][1]=pts[i][1]-my;}
  // sort for compare
  int idx[7];for(i=0;i<7;i++)idx[i]=i;
  for(i=0;i<7;i++)for(j=i+1;j<7;j++){
    if(t[idx[j]][0]<t[idx[i]][0]||(t[idx[j]][0]==t[idx[i]][0]&&t[idx[j]][1]<t[idx[i]][1])){int tmp=idx[i];idx[i]=idx[j];idx[j]=tmp;}
  }
  for(int k=0;k<nors;k++){
    int same=1;
    // compare sorted sets
    int a[7][2],b[7][2];
    for(i=0;i<7;i++){a[i][0]=t[idx[i]][0];a[i][1]=t[idx[i]][1];}
    // sort ors[k]
    int id2[7];for(i=0;i<7;i++)id2[i]=i;
    for(i=0;i<7;i++)for(j=i+1;j<7;j++){
      if(ors[k][id2[j]][0]<ors[k][id2[i]][0]||(ors[k][id2[j]][0]==ors[k][id2[i]][0]&&ors[k][id2[j]][1]<ors[k][id2[i]][1])){int tmp=id2[i];id2[i]=id2[j];id2[j]=tmp;}
    }
    for(i=0;i<7;i++){b[i][0]=ors[k][id2[i]][0];b[i][1]=ors[k][id2[i]][1];}
    for(i=0;i<7;i++) if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1]){same=0;break;}
    if(same)return;
  }
  for(i=0;i<7;i++){ors[nors][i][0]=t[i][0];ors[nors][i][1]=t[i][1];}
  nors++;
}

int pcells[MAXP][7];
int pn=0;
int chead[MAXC], cnext[MAXP];
int placed[MAXP]; int nplaced=0;
int covered[MAXC];
int holesUsed=0;
int order[MAXC]; // row-major indices
int solPlace[MAXP];
int best=-1;
long long nodes=0;
double tlimit=0;
int timeout=0;

// for a placement, bbox
int pbx0[MAXP],pbx1[MAXP],pby0[MAXP],pby1[MAXP];

int avail(int e){
  int p=e/7;
  for(int i=0;i<7;i++) if(covered[pcells[p][i]]) return 0;
  return 1;
}

// count available placements for cell c
int countAvail(int c){
  int n=0;
  for(int e=chead[c];e!=-1;e=cnext[e]) if(avail(e)) n++;
  return n;
}

int dfs(int pos){
  nodes++;
  if((nodes&1023)==0 && tlimit>0){ if(((double)clock())/CLOCKS_PER_SEC>tlimit){timeout=1;return 0;} }
  if(pos>=nc){
    if(nplaced>best){best=nplaced; for(int i=0;i<nplaced;i++) solPlace[i]=placed[i];
      fprintf(stderr,"best %d (holes %d)\n",best,holesUsed);}
    return 1;
  }
  int c=order[pos];
  if(covered[c]) return dfs(pos+1);
  // try placements
  int any=0;
  for(int e=chead[c];e!=-1;e=cnext[e]){
    if(!avail(e)) continue;
    any=1;
    int pe=e/7;
    for(int i=0;i<7;i++) covered[pcells[pe][i]]=1;
    placed[nplaced++]=pe;
    // forced hole propagation over bbox
    int savedHoles=holesUsed; int forced[16]; int nf=0; int ok=1;
    for(int y=pby0[pe];y<=pby1[pe]&&ok;y++)for(int x=pbx0[pe];x<=pbx1[pe];x++){
      int cc=y*W+x;
      if(covered[cc])continue;
      if(countAvail(cc)==0){ forced[nf++]=cc; holesUsed++; if(holesUsed>HOLES){ok=0;break;} }
    }
    if(ok){
      // recurse
      if(dfs(pos+1)) {return 1;}
    }
    holesUsed=savedHoles;
    nplaced--;
    for(int i=0;i<7;i++) covered[pcells[pe][i]]=0;
  }
  // make c a hole
  if(holesUsed<HOLES){
    holesUsed++;
    int r=dfs(pos+1);
    holesUsed--;
    if(r) return 1;
  }
  return 0;
}

int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);HOLES=atoi(argv[3]);
  tlimit=argc>4?atof(argv[4]):5.0;
  nc=W*H;
  // build orientations
  int base[7][2];
  for(int i=0;i<7;i++){base[i][0]=PX[i];base[i][1]=PY[i];}
  for(int r=0;r<4;r++){
    int t[7][2];
    for(int i=0;i<7;i++){t[i][0]=base[i][1];t[i][1]=-base[i][0];}
    memcpy(base,t,sizeof(t));
    addor(t);
    int m[7][2];
    for(int i=0;i<7;i++){m[i][0]=-t[i][0];m[i][1]=t[i][1];}
    addor(m);
  }
  fprintf(stderr,"nors=%d\n",nors);
  // placements
  for(int o=0;o<nors;o++){
    int mx=0,my=0;
    for(int i=0;i<7;i++){if(ors[o][i][0]>mx)mx=ors[o][i][0];if(ors[o][i][1]>my)my=ors[o][i][1];}
    for(int dx=0;dx+mx<W;dx++)for(int dy=0;dy+my<H;dy++){
      int ok=1; int bx0=999,bx1=-1,by0=999,by1=-1;
      for(int i=0;i<7;i++){
        int x=dx+ors[o][i][0], y=dy+ors[o][i][1];
        if(x<0||x>=W||y<0||y>=H){ok=0;break;}
        pcells[pn][i]=y*W+x;
        if(x<bx0)bx0=x; if(x>bx1)bx1=x; if(y<by0)by0=y; if(y>by1)by1=y;
      }
      if(!ok)continue;
      pbx0[pn]=bx0;pbx1[pn]=bx1;pby0[pn]=by0;pby1[pn]=by1;
      pn++;
    }
  }
  fprintf(stderr,"pn=%d\n",pn);
  for(int i=0;i<nc;i++)chead[i]=-1;
  for(int p=pn-1;p>=0;p--)for(int i=0;i<7;i++){int c=pcells[p][i];cnext[p*7+i]=chead[c];chead[c]=p*7+i;}
  for(int i=0;i<nc;i++)order[i]=i;
  memset(covered,0,sizeof(int)*nc);
  fprintf(stderr,"chead0=%d cnt=%d\n",chead[0],countAvail(0));
  int r=dfs(0);
  fprintf(stderr,"nodes=%lld best=%d timeout=%d\n",nodes,best,timeout);
  if(best>0){
    for(int i=0;i<best;i++){
      int p=solPlace[i];
      for(int j=0;j<7;j++){int c=pcells[p][j]; printf("%d %d ",c%W,c/W);}
      printf("\n");
    }
  }
  return 0;
}
