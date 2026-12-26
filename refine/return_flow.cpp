// Close well, exterior aerosol. Inputs in metres and range seconds.
// Low Mach number MAC projection for ambient gas only. The five fast
// cores remain separate, with inflow into their mixing sheets prescribed.
// The VDB output is relative suspended optical mass, not an exhaust CFD.
// Build: g++ -O3 -std=c++17 -fopenmp -fno-math-errno return_flow.cpp -o flow
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
#include <omp.h>

using std::min;
using std::max;
using std::vector;
using F = vector<float>;
constexpr float g = 9.80665f, hz = 96.f;
constexpr float Z0=1.25f, half=9.375f;
int n,L,N,Z;
float h;
struct Vec {
  float x,y,z;
  Vec operator+(Vec v)const{return {x+v.x,y+v.y,z+v.z};}
  Vec operator-(Vec v)const{return {x-v.x,y-v.y,z-v.z};}
  Vec operator*(float k)const{return {x*k,y*k,z*k};}
  float norm()const{return sqrtf(x*x+y*y+z*z);}
};
struct Flow {
   F x,y,z;
   Flow():x(N,-.285f),y(N,2.24f),z(N,0.f){}
   Vec center(int i)const{return {.5f*(x[i]+x[i-1]),.5f*(y[i]+y[i-n]),.5f*(z[i]+z[i-L])};}
};
inline float sat(float s){return max(0.f,min(1.f,s));}
inline float sm(float a,float b,float s){float w=sat((s-a)/(b-a));return w*w*(3-2*w);}
inline float mix(float a,float b,float t){return a+(b-a)*t;}
inline int index(int x,int y,int z){return x+n*y+L*z;}
struct Interp{
   int k;
   float u,v,w;
   explicit Interp(Vec p){
      float x=max(0.f,min(n-1.001f,p.x)),y=max(0.f,min(n-1.001f,p.y)),z=max(0.f,min(Z-1.001f,p.z));
      k=index(int(x),int(y),int(z));
      u=x-int(x); v=y-int(y); w=z-int(z);
   }
   float get(const F &a)const{
      auto layer=[&](int i){return mix(mix(a[i],a[i+1],u),mix(a[i+n],a[i+n+1],u),v);};
      return mix(layer(k),layer(k+L),w);
   }
   Vec sample(const Flow &a)const{return {get(a.x),get(a.y),get(a.z)};}
   float limit(const F &a,float val)const{
      float lo=a[k],hi=lo;
      for(int l:{k,k+n,k+L,k+L+n}){
         lo=min(lo,min(a[l],a[l+1]));hi=max(hi,max(a[l],a[l+1]));
      }
      return max(lo,min(hi,val));
   }
};
struct Column {
   float x,y,r,near,noz,well,fin,phi;
   Column(float x0,float y0):x(x0),y(y0){
      float a=fabsf(x),b=fabsf(y);
      r=sqrtf(x*x+y*y);near=hypotf(a-3.26789f,b-3.26789f);
      noz=min(r,near);
      well=max(a,b);fin=fabsf(a-b)*.70710678f;
      phi=atan2f(y,x);
   }
   int hull(float z,float dz)const{
      if(z<2.8f && well>=6.85f)return 1;
      // Replace fine blanket, pipe and stiffener profiles by their
      // envelope for normal-velocity boundary conditions.
      if(dz>=4.1f){
          if(r<5.04f || near<max(.38f,2.44f-.233f*(dz-4.18f)))return 2;
          if(fin<.095f && dz>4.89f && (dz<6.35f||r<9.60f-1.55f*(dz-6.35f)))return 2;
      }else if(dz>=0){
          if(noz<max(.76f,1.837f-dz*.239f)+.19f*sm(.16f,0.f,fabsf(dz-1.53f)))return 2;
      }
      return 0;
   }
};
struct Flake {
   int id; Vec p,v; float term,size,life;
   float rand01(unsigned &s){s=1664525u*s+1013904223u; return float(s>>8)/16777216.f;}
   Flake(int j,unsigned &s):id(j){
      auto r=[&](){return rand01(s);};
      float a=2.356194f+(r()-.5f)*2.1f;
      float R=5.51f+3.89f*r();
      float y=sinf(a),x=cosf(a);
      p={R*x,R*y,14.32f+.9f*r()};
      v={-1.15f+3.28f*(r()+r()-1.f),.22f+4.7f*(r()+r()-1.f),-8.37f-8.04f*r()};
      size=.028f+.103f*r()*r();
      term=10.8f+7.24f*r()+1.0f*(R-6.7f);life=1.44f;
   }
   bool advance(const Flow&U,float height){
      Vec offset={(p.x+half)/h-.5f,(p.y+half)/h-.5f,(p.z-Z0)/h-.5f};
      Vec du=Interp(offset).sample(U)-v;
      Vec a=du*(du.norm()*g/(term*term))-Vec{0,0,g};
      v=v+a*(1.f/hz);
      p=p+v*(1.f/hz);life-=1.f/hz;
      Column cell(p.x,p.y);
      return life>0.f&&p.z>2.825f&&p.z<16.f&&cell.r<11.f&&!cell.hull(p.z,p.z-height)
               &&!(p.z<height&&cell.noz<1.99f);
   }
};
#define CELL for(int z=1;z<Z-1;z++)for(int y=1;y<n-1;y++)for(int x=1;x<n-1;x++)
#define PAR _Pragma("omp parallel for schedule(static)")
int main(int argc,char**argv){
    if(argc!=5){fprintf(stderr,"Usage: flow out_folder grid_width pressure_iterations flakes_per_s < kinetics.txt\n");return 2;}
    const std::string dst=argv[1];
    n=atoi(argv[2]);int it=atoi(argv[3]);float rate=atof(argv[4]);
    if(n<60||n>384||it<3)return 2;
    L=n*n; h=2*half/n; Z=lroundf(15.f/h); N=Z*L;
    F d(N),a(N),b(N),P(N),Q(N),rhs(N),coef(N);
    Flow U,V,C;
    std::vector<unsigned char> wall(N);
    vector<Column> cols;
    for(int y=0;y<n;y++)for(int x=0;x<n;x++)cols.emplace_back((x+.5f)*h-half,(y+.5f)*h-half);
    vector<Flake> flakes;
    int id=0,frame;
    unsigned seed=5061954u;
    float t,height,lift,budget=0.f;
    FILE *chips=fopen((dst+"/fragments.csv").c_str(),"w");if(!chips)return 1;
    fprintf(chips,"tick,id,x,y,z,vx,vy,vz,size\n");
    printf("grid xyz %d %d %d h %.6f origin %.6f %.6f %.6f\n",n,n,Z,h,-half,-half,Z0);
    double start=omp_get_wtime();
    while(scanf("%d%f%f%f",&frame,&t,&height,&lift)==4){
      // Populate the staggered field and trace departure points from
      // cell centres. Interpolate the three positive faces separately.
      const float dt=1.f/hz, c=dt/h;
      PAR
      CELL{
        int i=index(x,y,z);
        Vec u=U.center(i);
        C.x[i]=u.x; C.y[i]=u.y; C.z[i]=u.z;
        float H=Z0+h*(z+.5f);
        wall[i]=cols[x+n*y].hull(H,H-height);
      }
      PAR
      CELL{
        int i=index(x,y,z);
        Vec p{float(x),float(y),float(z)};
        Vec u=U.center(i);
        Vec back=Interp(p-u*(.5f*c)).sample(C)*c;
        Interp src(p-back);
        a[i]=src.get(d);
        Vec w=src.sample(U);
        V.x[i]=w.x;V.y[i]=w.y;V.z[i]=w.z;
      }
      // MacCormack correction for the aerosol only. Clamp at departure
      // extrema, including the interface with clear air.
      PAR
      CELL{
        int i=index(x,y,z);
        Vec p{float(x),float(y),float(z)};
        Vec u=U.center(i);
        Vec back=Interp(p-u*(.5f*c)).sample(C)*c;
        float corr=d[i]-Interp(p+u*c).get(a);
        b[i]=Interp(p-back).limit(d,a[i]+.464f*corr)*.9968f;
      }
      // Relative extinction sources. Wet return from the older deflector
      // below the well, additional feed from deck runoff and the liner
      // curtain, a weak descending component outside the skin.
      PAR
      CELL{
        int i=index(x,y,z);
        const auto &k=cols[x+n*y];
        float H=Z0+h*(z+.5f),dz=H-height;
        if(wall[i]){b[i]=0;continue;}
        float v=k.phi;
        if(H<3.78f && k.well<6.81f){
            float ribbon=sm(1.90f,2.79f,k.noz)*sm(6.81f,6.11f,k.well);
            float layer=sm(3.63f,1.92f,H);
            float big=sinf(11*v-4.95f*t+H)*cosf(6*v+8.7f*t);
            float fine=sinf(34*v+18.6f*t-H*2.f)*sinf(17*v-20.f*t);
            float growth=.72f+.45f*sm(1.5f,2.26f,t)+.20f*sm(2.30f,2.66f,t);
            float load=ribbon*layer*(1.f+.48f*big+.44f*fine)*growth;
            if(load>0.f){
              b[i]=mix(b[i],load,.46f*layer);
              V.z[i]=mix(V.z[i],9.33f+4.65f*big+3.42f*fine,.39f*ribbon*layer);
              V.x[i]+=layer*(.47f*fine+.32f*big-.044f*k.x);
              V.y[i]+=layer*(.41f*big-.4f*fine-.026f*k.y);
            }
        }
        if(dz<.36f&&k.noz<2.14f){
            float suction=sm(2.14f,1.67f,k.noz)*sm(.36f,-.12f,dz);
            b[i]*=1.f-.825f*suction;
            V.z[i]=mix(V.z[i],-15.68f,.32f*suction);
        }
        if(H>13.6f&&k.r>5.f&&k.r<8.96f){
            float slip=sm(8.94f,6.03f,k.r)*sm(13.63f,15.66f,H);
            float plume=.59f+.36f*sinf(v*12.f+4.47f*t)+.27f*cosf(v*23.f-6.f*t);
            b[i]=mix(b[i],max(0.f,plume)*.476f,slip*.48f);
            V.z[i]=mix(V.z[i],-5.1f-plume*3.95f,.19f*slip);
        }
        V.z[i]+=min(1.f,b[i])*4.46f*dt;
      }
      // Normal flux at the tank follows the rising surface. Static walls
      // use free slip. Outer shell of cells is open at zero gauge pressure.
      PAR
      CELL{
        int i=index(x,y,z),m=wall[i];
        if(m||wall[i+1])V.x[i]=0.f;
        if(m||wall[i+n])V.y[i]=0.f;
        if(m||wall[i+L])V.z[i]=(m==2||wall[i+L]==2)?lift:0.f;
        if(x==1)V.x[i-1]=m?0.f:-.285f;
        if(y==1)V.y[i-n]=m?0.f:2.24f;
        if(z==1)V.z[i-L]=0.f;
      }
      double initial=0.;
      #pragma omp parallel for reduction(+:initial) schedule(static)
      CELL{
        int i=index(x,y,z);
        if(wall[i]){P[i]=rhs[i]=coef[i]=0.f; continue;}
        // Use fixed reservoir states for air entrainment at open faces.
        float div=(V.x[i]-V.x[i-1])+(V.y[i]-V.y[i-n])+(V.z[i]-V.z[i-L]);
        initial+=div*div;
        rhs[i]=-div;
        int free=0;for(int k:{-1,1,-n,n,-L,L})free+=!wall[i+k];
        coef[i]=free?1.f/free:0.f;
        P[i]*=.93f;
      }
      for(int k=0;k<it;k++){
        PAR
        CELL{
          int i=index(x,y,z);
          float value=(rhs[i]+P[i-1]+P[i+1]+P[i-n]+P[i+n]+P[i-L]+P[i+L])*coef[i];
          Q[i]=mix(P[i],value,.87f);
        }
        P.swap(Q);
      }
      PAR
      CELL{
        int i=index(x,y,z);
        if(!wall[i]){
           if(!wall[i+1])V.x[i]+=P[i]-P[i+1];
           if(!wall[i+n])V.y[i]+=P[i]-P[i+n];
           if(!wall[i+L])V.z[i]+=P[i]-P[i+L];
           if(x==1)V.x[i-1]=-.285f-P[i];
           if(y==1)V.y[i-n]=2.24f-P[i];
           if(z==1)V.z[i-L]=-P[i];
        }
      }
      double rms=0.,sum=0.;float speed=0.f;
      #pragma omp parallel for reduction(+:rms,sum) reduction(max:speed) schedule(static)
      CELL{
        int i=index(x,y,z);
        if(!wall[i]){
          float q=V.x[i]-V.x[i-1]+V.y[i]-V.y[i-n]+V.z[i]-V.z[i-L];
          rms+=q*q;sum+=b[i];speed=max(speed,V.center(i).norm());
        }
      }
      U.x.swap(V.x);U.y.swap(V.y);U.z.swap(V.z);d.swap(b);
      if(!(speed<124.f)||!std::isfinite(sum))return 4;
      budget+=rate*dt*(1.f+.27f*cosf(9.55f*t)+.09f*sinf(29.4f*t));
      while(budget>=1.f){flakes.emplace_back(++id,seed);budget-=1.f;}
      for(auto i=flakes.begin();i!=flakes.end();){
         if(!i->advance(U,height)){*i=flakes.back();flakes.pop_back();continue;}
         if(frame>=-4)fprintf(chips,"%d,%d,%.5f,%.5f,%.5f,%.4f,%.4f,%.4f,%.5f\n",
          frame,i->id,i->p.x,i->p.y,i->p.z,i->v.x,i->v.y,i->v.z,i->size);
         ++i;
      }
      if(frame>=0&&frame<=120&&frame%2==0){
         // OpenVDB is written by Blender's Python, xyz order not zyx.
         // The outer two metres fall to zero without a hard box cut.
         PAR
         CELL{
            auto &col=cols[x+n*y];int i=index(x,y,z);
            float H=Z0+h*(z+.5f);
            a[i]=d[i]*sm(half-h,half-2.31f,col.well)*sm(1.43f,2.70f,H)*sm(16.f,13.49f,H);
         }
         char file[64];snprintf(file,sizeof(file),"/%04d.raw",1+frame/2);
         FILE *out=fopen((dst+file).c_str(),"wb");if(!out)return 5;
         if(fwrite(a.data(),sizeof(float),N,out)!=size_t(N))return 6;
         fclose(out);
      }
      if(frame%8==0){
        printf("tick %+4d T %.4f z %.3f proj %.5f %.5f ratio %.4f umax %.2f mass %.2f fragments %d elapsed %.2f\n",
               frame,t,height,sqrt(initial/N),sqrt(rms/N),sqrt(rms/max(initial,1.e-14)),speed,sum*h*h*h,int(flakes.size()),omp_get_wtime()-start);
        fflush(stdout);
      }
    }
    fclose(chips);
    return 0;
}
