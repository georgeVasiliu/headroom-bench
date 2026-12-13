#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int ori[8][7][2]; int nori=0;
void addori(int s[7][2]){
  int mx=99,my=99;
  for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1];}
  int t[7][2];
  for(int i=0;i<7;i++){t[i][0]=s[i][0]-mx;t[i][1]=s[i][1]-my;}
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
    if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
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
int W,H,NCELL;
int pl[4000][7]; int npl;
int cs[2000], cl[30000];
unsigned char occ[2000];
int sol[300][7]; int nsol=0;
long long nodes, limit; int found=0;
void rec(int depth){
  if(found) return;
  if(nodes++>limit) return;
  int fe=-1;
  for(int c=0;c<NCELL;c++) if(!occ[c]){fe=c;break;}
  if(fe<0){found=1;nsol=depth;return;}
  for(int k=cs[fe];k<cs[fe+1];k++){
    int q=cl[k]; int ok=1;
    for(int j=0;j<7;j++) if(occ[pl[q][j]]){ok=0;break;}
    if(!ok) continue;
    for(int j=0;j<7;j++){occ[pl[q][j]]=1;sol[depth][j]=pl[q][j];}
    rec(depth+1);
    for(int j=0;j<7;j++) occ[pl[q][j]]=0;
    if(found||nodes>limit) return;
  }
}
int trywh(int w,int h,long long lim,FILE*out){
  W=w;H=h;NCELL=w*h;
  if(NCELL%7) return 0;
  if(NCELL>1900) return 0;
  npl=0;
  for(int o=0;o<nori;o++){
    int mw=0,mh=0;
    for(int j=0;j<7;j++){if(ori[o][j][0]>mw)mw=ori[o][j][0]; if(ori[o][j][1]>mh)mh=ori[o][j][1];}
    for(int dx=0;dx+mw<w;dx++)for(int dy=0;dy+mh<h;dy++){
      for(int j=0;j<7;j++) pl[npl][j]=(ori[o][j][1]+dy)*w+(ori[o][j][0]+dx);
      npl++;
    }
  }
  int cnt[2000]; memset(cnt,0,sizeof(int)*NCELL);
  for(int p=0;p<npl;p++) for(int j=0;j<7;j++) cnt[pl[p][j]]++;
  cs[0]=0; for(int c=0;c<NCELL;c++) cs[c+1]=cs[c]+cnt[c];
  int fill[2000]; memcpy(fill,cs,sizeof(int)*NCELL);
  for(int p=0;p<npl;p++) for(int j=0;j<7;j++) cl[fill[pl[p][j]]++]=p;
  memset(occ,0,sizeof(occ)); nodes=0; limit=lim; found=0; nsol=0;
  rec(0);
  if(found){
    fprintf(out,"%d %d TILED\n",w,h);
    for(int i=0;i<nsol;i++){for(int j=0;j<7;j++) fprintf(out,"%d %d ",sol[i][j]%w,sol[i][j]/w);fprintf(out,"\n");}
    return 1;
  }
  return 0;
}
int main(int argc,char**argv){
  build();
  FILE*out=fopen("rects.txt","w");
  double tl=argc>1?atof(argv[1]):20.0;
  clock_t t0=clock();
  for(int w=3;w<=23 && !found;w++){
    for(int h=w;h<=49;h++){
      if((w*h)%7) continue;
      if(w*h>1500) continue;
      if((double)(clock()-t0)/CLOCKS_PER_SEC>tl) {printf("timeout\n");goto done;}
      int r=trywh(w,h,2000000,out);
      printf("%dx%d %s (%.1fs)\n",w,h,r?"TILED":"no",(double)(clock()-t0)/CLOCKS_PER_SEC);
      fflush(stdout);
    }
  }
done:
  fclose(out);
  return 0;
}
