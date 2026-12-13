int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):10.0;
  if(argc>2) rngs = (unsigned long long)atoll(argv[2])*2654435761ULL+12345ULL;
  genshapes();
  for(int i=0;i<NCELL;i++) board[i]=-1;
  FILE*f=fopen(argv[3],"r");
  int v[14];
  while(1){
    int k=0;
    for(;k<14;k++){ if(fscanf(f,"%d",&v[k])!=1) break; }
    if(k<14) break;
    int c[7][2],minx=999,miny=999;
    for(int i=0;i<7;i++){c[i][0]=v[2*i];c[i][1]=v[2*i+1];if(c[i][0]<minx)minx=c[i][0];if(c[i][1]<miny)miny=c[i][1];}
    int ns=findshape(c);
    if(ns<0){printf("bad piece\n");return 1;}
    addpiece(ns,minx,miny);
  }
  fclose(f);
  printf("loaded %d\n",NP);
  snapshot(); savefile("/work/solution.txt");
  /* greedy fill leftovers */
  for(int y=0;y<H;y++)for(int x=0;x<W;x++){
    if(board[y*W+x]>=0) continue;
    for(int s=0;s<nsh;s++){
      int mw=0,mh=0;
      for(int i=0;i<7;i++){if(shp[s][i][0]>mw)mw=shp[s][i][0];if(shp[s][i][1]>mh)mh=shp[s][i][1];}
      int done=0;
      for(int dx=x-mw;dx<=x&&!done;dx++)for(int dy=y-mh;dy<=y&&!done;dy++){
        int has=0; for(int i=0;i<7;i++) if(shp[s][i][0]+dx==x&&shp[s][i][1]+dy==y){has=1;break;}
        if(has&&canplace(s,dx,dy)){addpiece(s,dx,dy);done=1;}
      }
    }
  }
  printf("greedy %d empty %d\n",NP,NCELL-NP*7);
  if(NP>bestScore){snapshot();savefile("/work/solution.txt");}
  fflush(stdout);
  clock_t t0=clock(); long long iters=0;
  static int cells[RMAXC];
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
    iters++;
    int ne=0; int ex[800],ey[800];
    for(int i=0;i<NCELL;i++) if(board[i]<0){ if(ne<800){ex[ne]=i%W;ey[ne]=i/W;} ne++;}
    int cx,cy;
    if(ne>0 && (xr()%100)<90){int k=xr()%(ne<800?ne:800);cx=ex[k];cy=ey[k];}
    else {cx=xr()%W;cy=xr()%H;}
    int w=5+(int)(xr()%7), h=5+(int)(xr()%7);
    int x0=cx-(int)(xr()%w), y0=cy-(int)(xr()%h);
    if(x0<0)x0=0;if(y0<0)y0=0;if(x0+w>W)x0=W-w;if(y0+h>H)y0=H-h;
    char inr[NCELL]; memset(inr,0,sizeof(inr));
    int nc2=0;
    for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){int c=y*W+x; if(!inr[c]){inr[c]=1;if(nc2<RMAXC)cells[nc2++]=c;}}
    for(int p=0;p<NP;p++){
      int s=PSH[p];int hit=0;
      for(int i=0;i<7;i++){int x=shp[s][i][0]+PDX[p],y=shp[s][i][1]+PDY[p]; if(x>=x0&&x<x0+w&&y>=y0&&y<y0+h){hit=1;break;}}
      if(hit) for(int i=0;i<7;i++){int c=(shp[s][i][1]+PDY[p])*W+shp[s][i][0]+PDX[p]; if(!inr[c]){inr[c]=1;if(nc2<RMAXC)cells[nc2++]=c;}}
    }
    if(nc2>=RMAXC) continue;
    long long lim=3000+(long long)(xr()%40000);
    solve_cells(cells,nc2,lim);
    if(NP>bestScore){snapshot();savefile("/work/solution.txt");printf("improve %d empty %d iter %lld\n",NP,NCELL-NP*7,iters);fflush(stdout);}
  }
  printf("final %d iters %lld\n",NP,iters);
  if(NP>bestScore){snapshot();savefile("/work/solution.txt");}
  return 0;
}
