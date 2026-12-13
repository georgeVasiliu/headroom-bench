#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int PIECE[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int shapes[8][7][2];int ns=0;
int R=8,C=8;
int main(){
  int cur[7][2];
  for(int i=0;i<7;i++){cur[i][0]=PIECE[i][0];cur[i][1]=PIECE[i][1];}
  for(int t=0;t<4;t++){
    for(int refl=0;refl<2;refl++){
      int s[7][2];
      for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];if(refl)x=-x;s[i][0]=x;s[i][1]=y;}
      int mx=1<<30,my=1<<30;
      for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}
      for(int i=0;i<7;i++){s[i][0]-=mx;s[i][1]-=my;}
      int dup=0;
      for(int k=0;k<ns;k++){int same=1;for(int i=0;i<7&&same;i++){int f=0;for(int j=0;j<7;j++)if(shapes[k][j][0]==s[i][0]&&shapes[k][j][1]==s[i][1]){f=1;break;}if(!f)same=0;}if(same){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){shapes[ns][i][0]=s[i][0];shapes[ns][i][1]=s[i][1];}ns++;}
    }
    int nxt[7][2];for(int i=0;i<7;i++){nxt[i][0]=cur[i][1];nxt[i][1]=-cur[i][0];}memcpy(cur,nxt,sizeof(cur));
  }
  int npl=0;
  for(int k=0;k<ns;k++){
    int h=0,w=0;for(int i=0;i<7;i++){if(shapes[k][i][0]>w)w=shapes[k][i][0];if(shapes[k][i][1]>h)h=shapes[k][i][1];}
    printf("shape %d h=%d w=%d\n",k,h,w);
    for(int r=0;r+h<R;r++)for(int c=0;c+w<C;c++)npl++;
  }
  printf("npl=%d\n",npl);
  /* check target 4-piece config cells */
  int want[4][7][2]={{{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}},
                     {{4,0},{4,1},{4,2},{4,3},{5,1},{6,0},{6,1}},
                     {{0,4},{0,5},{0,6},{0,7},{1,5},{2,4},{2,5}},
                     {{4,4},{4,5},{4,6},{4,7},{5,5},{6,4},{6,5}}};
  for(int q=0;q<4;q++){
    int found=0;
    for(int k=0;k<ns&&!found;k++){
      int dx=-1,dy=-1,ok=1;
      for(int i=0;i<7;i++){
        int x=want[q][i][0], y=want[q][i][1];
        int sx=-1,sy=-1;
        for(int j=0;j<7;j++) if(shapes[k][j][0]==x&&shapes[k][j][1]==y){sx=j;break;}
        (void)sx;(void)sy;
        if(sx<0){ok=0;break;}
      }
      if(ok){found=1;printf("piece %d matches shape %d (translation)\n",q,k);}
    }
    if(!found)printf("piece %d NOT found\n",q);
  }
}
