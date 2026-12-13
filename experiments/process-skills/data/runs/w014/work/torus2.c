#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int ori[8][7][2]; int nori=0;
void addori(int s[7][2]){int mx=99,my=99;for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}
 int t[7][2];for(int i=0;i<7;i++){t[i][0]=s[i][0]-mx;t[i][1]=s[i][1]-my;}
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
 for(int k=0;k<nori;k++){int eq=1;for(int i=0;i<7;i++)if(ori[k][i][0]!=t[i][0]||ori[k][i][1]!=t[i][1]){eq=0;break;}if(eq)return;}
 memcpy(ori[nori],t,sizeof(t));nori++;}
void build(){int cur[7][2];memcpy(cur,P,sizeof(P));for(int r=0;r<4;r++){int nxt[7][2];for(int i=0;i<7;i++){nxt[i][0]=cur[i][1];nxt[i][1]=-cur[i][0];}addori(nxt);
 int mir[7][2];for(int i=0;i<7;i++){mir[i][0]=-nxt[i][0];mir[i][1]=nxt[i][1];}addori(mir);memcpy(cur,nxt,sizeof(nxt));}}
int W,H,NC; int pl[20000][7]; int npl; int cs[800],cl[300000]; unsigned char occ[800];
int sol[200][7]; int nsol=0; long long nodes,limit; int found=0;
void rec(int depth){ if(found)return; if(nodes++>limit)return;
 int fe=-1; for(int c=0;c<NC;c++) if(!occ[c]){fe=c;break;}
 if(fe<0){found=1;nsol=depth;return;}
 for(int k=cs[fe];k<cs[fe+1];k++){int q=cl[k];int ok=1;for(int j=0;j<7;j++)if(occ[pl[q][j]]){ok=0;break;}
  if(!ok)continue; for(int j=0;j<7;j++){occ[pl[q][j]]=1;sol[depth][j]=pl[q][j];}
  rec(depth+1); for(int j=0;j<7;j++)occ[pl[q][j]]=0; if(found||nodes>limit)return;}}
int trytorus(int w,int h,long long lim){
 W=w;H=h;NC=w*h; if(NC%7||NC>760)return 0;
 npl=0;
 for(int o=0;o<nori;o++)for(int dx=0;dx<w;dx++)for(int dy=0;dy<h;dy++){
  int ok=1; for(int j=0;j<7;j++){int x=(ori[o][j][0]+dx)%w,y=(ori[o][j][1]+dy)%h; pl[npl][j]=y*w+x;}
  for(int a=0;a<7&&ok;a++)for(int b=a+1;b<7;b++)if(pl[npl][a]==pl[npl][b]){ok=0;break;}
  if(ok)npl++;}
 int cnt[800];memset(cnt,0,sizeof(int)*NC);
 for(int p=0;p<npl;p++)for(int j=0;j<7;j++)cnt[pl[p][j]]++;
 cs[0]=0;for(int c=0;c<NC;c++)cs[c+1]=cs[c]+cnt[c];
 int fill[800];memcpy(fill,cs,sizeof(int)*NC);
 for(int p=0;p<npl;p++)for(int j=0;j<7;j++)cl[fill[pl[p][j]]++]=p;
 memset(occ,0,sizeof(occ));nodes=0;limit=lim;found=0;nsol=0;
 rec(0);
 if(found){ printf("%dx%d TORUS TILED\n",w,h);
  char fn[64]; sprintf(fn,"torus_%dx%d.txt",w,h);
  FILE*f=fopen(fn,"w"); fprintf(f,"%d %d\n",w,h);
  for(int i=0;i<nsol;i++){for(int j=0;j<7;j++)fprintf(f,"%d %d ",sol[i][j]%w,sol[i][j]/w);fprintf(f,"\n");}
  fclose(f); return 1;}
 return 0;}
int main(int argc,char**argv){
 build(); long long lim=argc>1?atoll(argv[1]):5000000;
 int dims[][2]={{47,7},{46,7},{45,7},{44,7},{43,7},{42,7},{47,14},{44,14},{42,14},{47,21},{40,7},{41,7}};
 for(int i=0;i<12;i++){ clock_t t0=clock();
  int r=trytorus(dims[i][0],dims[i][1],lim);
  printf("%dx%d %s nodes=%lld %.1fs\n",dims[i][0],dims[i][1],r?"TILED":"no",nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);
  fflush(stdout);
  if(r){printf("STOP\n");break;}
 }
 return 0;}
