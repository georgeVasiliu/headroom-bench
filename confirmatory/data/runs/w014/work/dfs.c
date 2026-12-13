#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define CELLS (N*N)
#define MAXP 40000

static int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};

int ori[8][7][2]; int nori=0;

void addori(int s[7][2]){
  // normalize
  int mx=99,my=99;
  for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1];}
  int t[7][2];
  for(int i=0;i<7;i++){t[i][0]=s[i][0]-mx;t[i][1]=s[i][1]-my;}
  // sort
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
    if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
  }
  for(int k=0;k<nori;k++){int eq=1;for(int i=0;i<7;i++)if(ori[k][i][0]!=t[i][0]||ori[k][i][1]!=t[i][1]){eq=0;break;}if(eq)return;}
  memcpy(ori[nori],t,sizeof(t)); nori++;
}
void build(){
  int cur[7][2]; memcpy(cur,P,sizeof(P));
  for(int r=0;r<4;r++){
    int nxt[7][2];
    for(int i=0;i<7;i++){nxt[i][0]=cur[i][1];nxt[i][1]=-cur[i][0];}
    addori(nxt);
    int mir[7][2];
    for(int i=0;i<7;i++){mir[i][0]=-nxt[i][0];mir[i][1]=nxt[i][1];}
    addori(mir);
    memcpy(cur,nxt,sizeof(nxt));
  }
}

// placements: list of 7 cell indices
int *plcells; int npl=0;
int *cellstart; int *celllist; // placements covering cell c: celllist[cellstart[c]..cellstart[c+1])

unsigned char occ[CELLS];
int sol[400][7]; int nsol=0; int best=0; int solpiece[400];
int pieces[400][7];
long long nodes=0, nodelimit=0;
int holes_max=4;

void emit(int depth){
  int holes=0;
  // count
  if(depth>best){
    best=depth;
    printf("pieces=%d holes=%d nodes=%lld\n",depth, CELLS-7*depth, nodes);
    fflush(stdout);
    // save
    FILE*f=fopen("best_c.txt","w");
    for(int i=0;i<depth;i++){
      for(int j=0;j<7;j++){int c=pieces[i][j]; fprintf(f,"%d %d ",c/N,c%N);}
      fprintf(f,"\n");
    }
    fclose(f);
  }
}

// check remaining cells congruent
void rec(int depth,int holes_left){
  nodes++;
  if(nodelimit && nodes>nodelimit) return;
  int first=-1, rem=0;
  for(int c=0;c<CELLS;c++) if(!occ[c]){rem++; if(first<0)first=c;}
  if(first<0){ emit(depth); return; }
  // pruning: rem - h ≡ 0 mod 7 for some 0<=h<=holes_left
  int r=rem%7; int ok=0;
  for(int h=0;h<=holes_left;h++) if((rem-h)%7==0){ok=1;break;}
  if(!ok) return;
  // also max pieces bound: rem/7 + depth <= 315 else no improvement needed
  // branch
  for(int k=cellstart[first];k<cellstart[first+1];k++){
    int p=celllist[k];
    int *cl=plcells+p*7;
    int okk=1;
    for(int j=0;j<7;j++) if(occ[cl[j]]){okk=0;break;}
    if(!okk) continue;
    for(int j=0;j<7;j++){occ[cl[j]]=1;pieces[depth][j]=cl[j];}
    rec(depth+1,holes_left);
    for(int j=0;j<7;j++) occ[cl[j]]=0;
    if(nodelimit && nodes>nodelimit) return;
  }
  if(holes_left>0){
    occ[first]=2;
    rec(depth,holes_left-1);
    occ[first]=0;
  }
}

int main(int argc,char**argv){
  build();
  printf("orientations=%d\n",nori);
  for(int i=0;i<nori;i++){printf("ori %d:",i);for(int j=0;j<7;j++)printf(" (%d,%d)",ori[i][j][0],ori[i][j][1]);printf("\n");}
  nodelimit = argc>1?atoll(argv[1]):0;
  // build placements
  plcells=malloc(sizeof(int)*MAXP*7);
  cellstart=malloc(sizeof(int)*(CELLS+1));
  int cnt[CELLS]; memset(cnt,0,sizeof(cnt));
  for(int o=0;o<nori;o++){
    int w=0,h=0;
    for(int j=0;j<7;j++){if(ori[o][j][0]>w)w=ori[o][j][0]; if(ori[o][j][1]>h)h=ori[o][j][1];}
    for(int dx=0;dx+w<N;dx++)for(int dy=0;dy+h<N;dy++){
      int *cl=plcells+npl*7;
      for(int j=0;j<7;j++) cl[j]=(ori[o][j][1]+dy)*N+(ori[o][j][0]+dx);
      for(int j=0;j<7;j++) cnt[cl[j]]++;
      npl++;
    }
  }
  printf("placements=%d\n",npl);
  cellstart[0]=0;
  for(int c=0;c<CELLS;c++) cellstart[c+1]=cellstart[c]+cnt[c];
  celllist=malloc(sizeof(int)*npl*7);
  int *fill=malloc(sizeof(int)*CELLS); memcpy(fill,cellstart,sizeof(int)*CELLS);
  for(int p=0;p<npl;p++){int*cl=plcells+p*7;for(int j=0;j<7;j++) celllist[fill[cl[j]]++]=p;}
  memset(occ,0,sizeof(occ));
  rec(0,holes_max);
  printf("done best=%d nodes=%lld\n",best,nodes);
  return 0;
}
