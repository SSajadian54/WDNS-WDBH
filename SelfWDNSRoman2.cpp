#include <stdlib.h>
#include <stdio.h>
#include <string>
#include <math.h>
#include <fstream>
#include <iostream>
#include <sys/time.h>
#include <sys/timeb.h>
#include <cmath>
#include "VBBinaryLensingLibrary.h"

using std::cout;
using std::endl;
using std::cin;

///############################################################################

const int    Num=10000;
const double MaxD=5.0;///kpc
const double step=MaxD/(double)Num/1.0;///step in kpc
const double KBol=1.380649*pow(10.0,-23.0);
const double Hplank=6.62607015*pow(10.0,-34.0);
const double RA =180.0/M_PI;
const double KP =3.08568025*pow(10.,19); // in meter.
const double G  = 6.67384*pow(10.,-11.0);// in [m^3/s^2*kg].
const double velocity=299792458.0;//velosity of light  m/s
const double Msun=1.98892*pow(10.,30.0); //in [kg].
const double AU=1.495978707*pow(10.0,11.0);
const double Rsun=6.9634*pow(10.0,8.0); ///solar radius [meter]
const double Tefsun= 5772.0;//kelvin
const double Avks=double(8.20922);
const double year=double(365.2425);//days
const double binary_fraction=double(2.0/3.0);
const double Dsun=8.0;
const double rho0[8]={4.0,7.9,6.2,4.0,5.8,4.9,6.6,3.96};///considering WD
const double d0[8]=  {0.073117,0.0216524,0.0217405,0.0217901,0.0218061,0.0218118,0.0218121,0.0218121};
const double epci[8]={0.014,0.0268,0.0375,0.0551,0.0696,0.0785,0.0791,0.0791};
const double corr[8]={1.0,7.9/4.48419,6.2/3.52112,4.0/2.27237,5.8/3.29525,4.9/2.78402, 6.6/3.74991, 3.96/2.24994};

///############################################################################

const int    M=6+1;  //filter ugrizy
const double Tobs=   62.0;///LSST observational time 10 years
const double cadence=15.16/(60.0*24.0);//in days 
const double Sigma[M]= {0.022,0.02,0.017,0.017,0.027,0.027,0.025};
const double detect[M]={23.4, 24.6, 24.3, 23.6, 22.9, 21.7, 26.0};///depth of single visit in ugriz
const double satu[M]=  {15.2, 16.3, 16.0, 15.3, 14.6, 13.4, 14.8};///saturation limit of single visit in ugriz
const double FWHM[M]=  {1.22087,1.10136,0.993103,0.967076,0.951766,0.936578, 0.33};//LSST [arcsec] W149
const double AlAv[M]=  {1.55214, 1.17507, 0.870652, 0.665363, 0.509012, 0.423462, 0.225};// u g r i z y W149

///############################################################################

const int Nl=int(96);//W149RomanThough.txt
const int NTe=int(51);//NS teff versus age 
const int nmet=70; 
const int YZ=3578;//// No.yzma.txt rows
const int Nli=int(798);  
const int NB=int(1000); 
const int nbh=int(30);  
const int nx=9051; 
const int ny=9051;  
const int nw=1772;///rows in WDCat.dat
const double thre=0.0005; 
const double AlAvt[4]={0.791986524645539, 0.617155245862836, 1.0386670640894, 0.601810722049874};
const double sigma[4]={0.017, 0.02, 0.02, 0.02};// G, T, BP, RP  Table (2) Cardeli
const int N1=29786, N2=28809, N3=4650, N4=134;///CMD_BESANCON, thinD, bulge, thickD, halo 10/08/1402

//x=1.0/wave    ///https://heasarc.gsfc.nasa.gov/docs/tess/the-tess-space-telescope.html
//y=x-1.82
//a=1.0+0.17699*y-0.50447*y*y-0.02427*y*y*y+0.72085*y*y*y*y+ 0.01979*y*y*y*y*y-0.7753*y*y*y*y*y*y+0.32999*y*y*y*y*y*y*y
//b=1.41338*y+2.28305*y*y+1.07233*y*y*y-5.38434*y*y*y*y-0.62251*y*y*y*y*y+5.3026*y*y*y*y*y*y-2.09002*y*y*y*y*y*y*y
//AlAv=a+b/3.1

///############################################################################

struct source{//WD
    int    num;  
    double Ds,TET, FI, lat, lon, ros, limb;
    double rho_disk[Num],rho_ThD[Num],rho_halo[Num],rho_stars[Num],rho_bulge[Num];
    double Rostar0[Num],Rostari[Num],Nstari[Num];
    double Nstart, Rostart, Romaxs, Romins, nstart, nstarti;
    double Fluxb[M], nsbl[M]; 
    double magb[M], Ai[M], Mab[M], Map[M], blend[M];
    double Teff, Rstar, mass, Logg;
    double magG, magBP, magRP;
    double age, metal;  
};
struct limbD{
    double Logg[Nli],Tef[Nli], Limb[Nli];  
};
struct lens{//NS
    int    flag;  
    double ecen, inc, tet, tp, period, a; 
    double phi, RE;   
    double magG, magBP, magRP;
    double ratio, q, MBH, RBH, Map[M], Mab[M], Teff, age;
    double dx, dy, xi, yi,xsi, ysi, xsc, ysc, num0, num1, Dls, Dl;
    double mass[nw], radius[nw], logg[nw], teff[nw], G[nw], BP[nw], RP[nw], dist[nw], lgal[nw], bgal[nw];
};
struct extinc{
   double dis[100];///distance
   double Extks[100];///ks-band extinction
   double Aks;
   int    flag; 
};
struct CMD{  
    double tef_d[N1], age_d[N1],mass_d[N1], Mab_d[M][N1],rs_d[N1],typ_d[N1];int cl_d[N1];///thin disk
    double tef_b[N2], age_b[N2],mass_b[N2], Mab_b[M][N2],rs_b[N2],typ_b[N2];int cl_b[N2];/// bulge
    double tef_t[N3], age_t[N3],mass_t[N3], Mab_t[M][N3],rs_t[N3],typ_t[N3];int cl_t[N3];///thick disk
    double tef_h[N4], age_h[N4],mass_h[N4], Mab_h[M][N4],rs_h[N4],typ_h[N4];int cl_h[N4];/// halo
};
struct magnit{
   int    count[nmet], number[nmet]; 
   double mu, mg, mr, mi, mz, my, V, R, I, Bb, w149, J, H, Ks;  
   double Metal[nmet], Age[YZ], mm[YZ], B[YZ], M[YZ];   
};
struct RatioCal{
  double lumiL, lumiS; 
  double wave[Nl], throu[Nl]; 
  double age[NTe],  tef[NTe]; 
  double waven, Fpl0, Fpl1;  
};
///############################################################################
int    Extinction(extinc & ex, double, double );
double Interpol(double ds, extinc & ex);
void   Disk_model(source & s, int);
void   read_cmd(CMD & cm);
void   blending(source & s, extinc & ex, CMD & cm);  
double RandN(double sigma,double);
double RandR(double down, double up);
double Fluxlimb(double limb, double rstar);  
double Kepler(double phi, double ecen); 
double Bessel(int n,double x); 
void   LensEq2(source & s, lens & l, double, double );
void   FiniteLens(source & s, lens & l, double , double , double, double);
double LimbF(limbD & li, double, double); 
void   Magtran(magnit & ma, double, double, double, double, double);
double NSTeff(RatioCal & rc ,  double age); 
void   Ratio(RatioCal & rc, double, double, double, double);  
double Fplank(double, double);  


time_t   _timeNow;
unsigned int _randVal;
unsigned int _dummyVal;
FILE * _randStream;


///############################################################################
///===========================================================================//
///                                                                           //
///                  Main program                                             //
///                                                                           //
///===========================================================================//	
int main()
{
   time(&_timeNow);
   _randStream = fopen("/dev/urandom", "r");
   _dummyVal = fread(&_randVal, sizeof(_randVal), 1, _randStream);
   srand(_randVal);
   time( &_timeNow);
   printf("START time:   %s",ctime(&_timeNow));
      
     
   VBBinaryLensing vbb;
   vbb.Tol=1.e-5;
   vbb.a1 =0.0;  
   vbb.LoadESPLTable("./ESPL.tbl");
  
  
  
   lens l;
   CMD cm;  
   source s;
   extinc ex;
   limbD li;  
   magnit ma; 
   RatioCal rc;
   read_cmd(cm); 
    
 
   FILE* film;  
   FILE* distr0;
   FILE* distr1;
   FILE* dopp;
   FILE* wdcat; 
   FILE* meta;
   FILE* yz;  
   
   int  initial= int(15000);  
   int  interval=int(5000); 
   
   char   filenam0[40], filenam1[40], filenam2[40];
   sprintf(filenam0,"./files/light/lcWDNS2/files/%c%c%d.dat",'C','_',2);
   distr0=fopen(filenam0,"a+"); 
   fclose(distr0);    
   
   
   sprintf(filenam1,"./files/light/lcWDNS2/files/%c%c%d.dat",'D','_',2);
   distr1=fopen(filenam1,"a+"); 
   fclose(distr1);  
    
   
   
   
///HHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHH
   
   long int ID; 
   int    count, self, nstep, Flag, Flags, nums, ffd;    

   double ksi, x0, y0, x1, y1, z1, dis; 
   double slon, slat, llon, llat, fmbh, ftest, rho;  
   double phase, u, us, Astar,  disp, dt, dt0, ffl;   
   double proj, tim, finl, SourceA, Astar2, Roche; 
   double Dist1,Dist0, extG, extBP, extRP, Av, emax, paral;  
   double lonn0, lat0, ggg, base;


   

   
   dopp=fopen("./files/WDlimb.txt","r");
   for(int i=0; i<Nli; ++i){
   fscanf(dopp,"%lf   %lf   %lf\n",&li.Logg[i], &li.Tef[i], &li.Limb[i]); }
   fclose(dopp);     
   cout<<"********** File TESS_Throught.txt was read ************"<<endl;    
   
   
   
   dopp=fopen("./files/NSTeff.txt","r");
   for(int i=0;  i<NTe;  ++i){//https://ui.adsabs.harvard.edu/abs/2018qcs..confa1001T/abstract  Fig1, Mass=1.1Msun
   fscanf(dopp,"%lf  %lf\n",&rc.age[i], &rc.tef[i]);}
   fclose(dopp);
   cout<<"********** File NSTeff.txt & TESS_Trough were read *******"<<endl; 
  
  
   dopp=fopen("./files/W149RomanThough.txt","r");//Penny et al.,  2019 Figure (1)
   for(int i=0;  i<Nl;  ++i){
   fscanf(dopp,"%lf  %lf\n",&rc.wave[i], &rc.throu[i]);
   rc.wave[i]=rc.wave[i]*1000.0;}///nano meter   
   fclose(dopp); 
  
        
   wdcat=fopen("./files/WDCat.dat","r");
   if(!wdcat){ cout<<"cannot read wdcat.dat "<<endl; exit(0);}
   for(int i=0; i<nw; ++i){//ID, Teff, logg, mass, parallax(mas), G, BP,  RP, radius, lgal, bgal
   fscanf(wdcat,"%d   %lf  %lf  %lf  %lf  %lf  %lf  %lf  %lf  %lf  %lf\n",
   &ID, &l.teff[i], &l.logg[i], &l.mass[i], &paral, &l.G[i], &l.BP[i], &l.RP[i], &l.radius[i], &l.lgal[i], &l.bgal[i]);  
   l.G[i]  -=5.0*log10(100.0/paral);  
   l.BP[i] -=5.0*log10(100.0/paral);  
   l.RP[i] -=5.0*log10(100.0/paral);
   l.dist[i]=double(1.0/paral); }
   fclose(wdcat); 
   cout<<"**************** File WDcat.dat was read **************"<<endl;    
   
   
   

   meta=fopen("./files/metal.txt","r"); 
   for(int i=0; i<nmet; ++i){
   fscanf(meta,"%lf   %d  %d\n",&ma.Metal[i],&ma.count[i],&ma.number[i]);}
   fclose(meta);
   cout<<"**************** File metal.dat was read **************"<<endl;     

   yz=fopen("./files/yzma.txt", "r"); 
   for(int i=0; i<YZ; ++i){
   fscanf(yz,"%lf  %lf  %lf  %lf\n",&ma.Age[i],&ma.mm[i],&ma.B[i],&ma.M[i]);}
   fclose(yz); 
   cout<<"**************** File yzma.dat was read **************"<<endl;    
   
  
             
   
   
   

///HHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHH
   for(count=int(1+initial); count< int(interval+initial); ++count) { 
   
   if(count%7==0) {lonn0=1.3;  lat0=-0.875; }
   if(count%7==1) {lonn0=0.9;  lat0=-0.875; }
   if(count%7==2) {lonn0=1.3;  lat0=-1.625; }
   if(count%7==3) {lonn0=0.9;  lat0=-1.675; }
   if(count%7==4) {lonn0=0.5;  lat0=-1.675; }
   if(count%7==5) {lonn0=0.1;  lat0=-1.675; }
   if(count%7==6) {lonn0=-0.3; lat0=-1.675; }
   
   s.lat= lat0+ double(RandR(-0.375,0.375));
   s.lon =lonn0+double(RandR(-0.200,0.200));
   if(s.lon<=0.0)   s.lon +=360.0;
   s.TET=(360.0-s.lon)/RA;
   s.FI=s.lat/RA;
   Disk_model(s,int(count));
   ex.flag=-1;
   ex.flag=Extinction(ex, double(s.lon), double(s.lat)); 
   blending(s, ex, cm);  
   
   do{
   nums=int(RandR(1.0,Num-1.0));
   rho=RandR(s.Romins , s.Romaxs); 
   Dist0=double(nums*step);
   }while(rho>s.Rostari[nums] or Dist0<0.0 or Dist0>MaxD); 

    
 
    
   do{//non contacting binaries
   s.num=  int(RandR(0.0,nw-1.0));
   s.mass= l.mass[s.num];
   s.Rstar=l.radius[s.num];
   s.Logg= l.logg[s.num]; 
   s.Teff= l.teff[s.num];
   slon=   l.lgal[s.num];
   slat=   l.bgal[s.num];    
   if(slon<=0.0) slon+=360.0;

   do{//NS_mass
   l.MBH=RandR(0.5,2.4);//https://iopscience.iop.org/article/10.1088/0004-637X/757/1/55/pdf
   fmbh=exp(-0.5*(l.MBH-1.28)*(l.MBH-1.28)/(0.24*0.24));//+0.5*exp(-0.5*(l.MBH-1.73)*(l.MBH-1.73)/(0.3*0.3));
   ftest=RandR(0.0,1.5);   
   }while(ftest>fmbh); 
   
   l.a=RandR(log10(3.0*s.Rstar),log10(1000000.0*s.Rstar) );
   l.a=pow(10.0,l.a)*Rsun;
   l.period=sqrt(4.0*M_PI*M_PI/(G*Msun*(s.mass+l.MBH)))*pow(l.a,1.5)/(3600.0*24.0);//days   
   l.q=double(l.MBH/s.mass);
   Roche=l.a-l.a*0.49*pow(l.q,2.0/3.0)/(0.6*pow(l.q,2.0/3.0)+log(1.0+pow(l.q,1.0/3.0)));
   if(Roche<0.0 or l.period<0.0 or l.MBH<0.0 or s.mass<0.0 or s.num<0 or s.num>nw){
   cout<<"Error Roche:  "<<Roche/s.Rstar/Rsun<<"\t q:  "<<l.q<<"\t s.num: "<<s.num<<endl; 
   cout<<"l.a:  "<<l.a<<"\t MBH:  "<<l.MBH<<endl; int uue; cin>>uue; }
   }while(Roche<double(s.Rstar*Rsun)); 
   
   
   if(l.MBH>=0.3 and l.MBH<=1.7) l.RBH=RandR(11.5, 12.5)*1000.0/Rsun;//in Rsun
   else if(l.MBH<0.3)            l.RBH=RandR(12.5, 15.0)*1000.0/Rsun;//in Rsun 
   else if(l.MBH>1.7)            l.RBH=RandR(10.0, 11.5)*1000.0/Rsun;// in Rsun
   s.limb=LimbF(li, s.Teff, s.Logg);
   emax=double(0.8-8.0*exp(-pow(6.0*l.period,0.35)));//Fig 7
   if(emax<0.0)  emax=0.0; 
   if(emax>1.0)  emax=1.0;
   if(emax<0.0 or emax>1.0){cout<<"Error emax: "<<emax<<"\t period:  "<<l.period<<endl; int yyw; cin>> yyw; } 
   l.ecen=RandR(0.0,emax);
   l.tp=  RandR(0.0,l.period); 
   l.inc= RandR(0.0, 8.0)*M_PI/180.0;//rad
   l.tet= RandR(0.1,359.9)*M_PI/180.0;//rad
  
  
   Dist1=double(l.dist[s.num]);//WD_distance 
   ex.flag=-1;
   ex.flag=Extinction(ex, double(slon), double(slat) ); 
   if(ex.flag>0) Av=double(Interpol(Dist1,ex)*Avks);
   else          Av=double(0.7*Dist1); 
   if(Av<0.0)    Av=0.0;
   extG= double(Av*AlAvt[0])+RandN(sigma[0],1.5);//G
   extBP=double(Av*AlAvt[2])+RandN(sigma[2],1.5);//BP
   extRP=double(Av*AlAvt[3])+RandN(sigma[3],1.5);//RP
   if(extG<0.0)  extG =0.0;
   if(extBP<0.0) extBP=0.0;
   if(extRP<0.0) extRP=0.0;
   s.magG=  l.G[s.num]-extG;///absolute magnitude
   s.magBP=l.BP[s.num]-extBP;  
   s.magRP=l.RP[s.num]-extRP;  
   s.age=8.0+RandN(1.5,2.5); 
   s.metal=double(ma.Metal[int(RandR(1.0,60.0))]*(1.0+RandN(0.5,2.5))); 
   Magtran(ma, s.magG, s.magBP, s.magRP,  s.metal, s.age);
   s.Mab[0]=ma.mu;
   s.Mab[1]=ma.mg;
   s.Mab[2]=ma.mr;
   s.Mab[3]=ma.mi;
   s.Mab[4]=ma.mz;
   s.Mab[5]=ma.my;  
   s.Mab[6]=ma.w149; 
  
 
   ex.flag=-1;
   ex.flag=Extinction(ex, double(s.lon), double(s.lat) ); 
   if(ex.flag>0) Av=double(Interpol(Dist0,ex)*Avks);
   else          Av=double(0.7*Dist0); 
   if(Av<0.0)    Av=0.0;
   for(int i=0; i<M; ++i){
   s.Ai[i]=double(Av*AlAv[i])+RandN(Sigma[i],1.5);
   if(s.Ai[i]<0.0) s.Ai[i] =0.0; 
   s.Map[i] = s.Mab[i]+5.0*log10(Dist0*100.0)+s.Ai[i];
   s.magb[i]=-2.5*log10(pow(10.0,-0.4*s.Map[i])+s.Fluxb[i]);
   s.blend[i]=(pow(10.0,-0.4*s.Map[i]))/(pow(10.0,-0.4*s.Map[i])+s.Fluxb[i]);} 
 
 
   l.age=RandR( 4.0,8.0);//Fig log10[T(years)]
   l.Teff=NSTeff(rc, l.age);//Kelvin
   Ratio(rc, s.Teff, s.Rstar, l.Teff, l.RBH);   
   l.ratio=double(rc.lumiL/rc.lumiS);//NS/WD   
   dt=double(l.period/5500.0);///days
   l.dx=0.005563545; 
   l.dy=0.005563545;
   dt0 =dt; 
   Flag=-1;
   Flags=0;
   ffd=0;
   if(s.magb[6]<=detect[6] and s.magb[6]>=satu[6]) ffd+=1;
   ggg= RandR(0.0,1.0); 
   
   
   
   if(l.ratio>1.0 or l.ratio<0.0 or l.Teff<1000.0  or l.Teff>1.0e8 or l.age<2.5 or l.age>8.0 or rc.lumiS>1.0 or 
   rc.lumiS<0.0 or rc.lumiL>1.0 or rc.lumiL<0.0 or l.MBH<0.5 or l.MBH>2.4 or l.ecen<0 or l.ecen>1 or 
   (l.RBH*Rsun)<10000 or (l.RBH*Rsun)>15000 or s.limb>1.0 or s.limb<0.1 or Dist0<0.0 or Dist0>5.0){
   cout<<"Error WD_Teff: "<<s.Teff<<"\t WD_Rstar/Rsun:  "<<s.Rstar<<endl;
   cout<<"NS_Age:  "<<l.age<<"\t NS_Teff:  "<<l.Teff<<"\t NS_Radius/Rsun: "<<l.RBH<<endl; 
   cout<<"LumiNS:  "<<rc.lumiL<<"\t  LumiWD:  "<<rc.lumiS<<"\t Ratio: "<<l.ratio<<endl;
   cout<<"ecentrcity:  "<<l.ecen<<"\t MBH:  "<<l.MBH<<endl;   int  iie; cin>>iie;}
   
 
 
 
 
if(ffd>0 and l.period<=Tobs and l.period>=1.0 and ggg<s.blend[6]){
   
   
   
   Flags=1; 
   sprintf(filenam2,"./files/light/lcWDNS2/files/%c%c%d.dat",'M','_',int(count));
   film=fopen(filenam2,"w");  
   nstep=0;
   for(tim=0.0; tim<=l.period; tim+=dt0){
   nstep+=1;
   l.phi=double((tim-l.tp)*2.0*M_PI/l.period); 
   if(l.ecen<0.01) ksi=l.phi;
   else            ksi=Kepler(l.phi , l.ecen);
   x0=l.a*(cos(ksi)-l.ecen);//major axis [m]
   y0=l.a*sin(ksi)*sqrt(1.0-l.ecen*l.ecen);//minor axis [m]
   y1=              y0*cos(l.tet)+x0*sin(l.tet);//[m]
   x1= cos(l.inc)*(-y0*sin(l.tet)+x0*cos(l.tet));//[m]
   z1=-sin(l.inc)*(-y0*sin(l.tet)+x0*cos(l.tet));//[m]
   dis =sqrt(x1*x1 + y1*y1 + z1*z1)+1.0e-50;//[m] 
   disp=sqrt(y1*y1 + z1*z1)+1.0e-50;///meter
   phase=acos(-x1/dis);
   Astar=1.0; 
   Astar2=1.0;
   l.num0=0.0; l.num1=0.0; finl=0.0;
   self=0; 
     
     
   if(x1<-0.0001){//Lensing of source star by lens
   l.Dl=Dist0*KP;//meter
   s.Ds=Dist0*KP+fabs(x1);//meter
   l.Dls=fabs(x1);//[m]
   proj=double(l.Dl/s.Ds);
   l.RE=sqrt(4.0*G*Msun*l.MBH)*sqrt(l.Dls*proj)/velocity+1.0e-50;
   s.ros=fabs(s.Rstar*Rsun*proj/l.RE); 
   SourceA=double(M_PI*s.ros*s.ros*(1.0-s.limb/3.0)/(l.dx*l.dy));
   u=fabs(disp/l.RE);
   l.xsc=double(y1/l.RE);  
   l.ysc=double(z1/l.RE);
   if(s.ros>1.0) ffl=s.ros;
   else          ffl=  1.0;
   if(u<float(25.0*ffl)){
   self=1;
   if(Flag!=1){dt0=dt/35.0;  Flag=1;   if(dt0>cadence) dt0=double(cadence);} 
   if(s.ros>100.0){//Valerio_Magnification
   if(u<s.ros){Astar=double(1.0+2.0/s.ros/s.ros);        }
   else       {Astar=double(u*u+2.0)/sqrt(u*u*(u*u+4.0));}}
   else{vbb.a1=s.limb;  Astar=vbb.ESPLMag2(u,s.ros);}
   FiniteLens(s,l, double(l.MBH), double(l.RBH), double(s.limb), double(u));
   finl=   double(l.num1/SourceA);
   Astar2= double(l.num0/SourceA);}}
   
  
   
   if(x1>0.0001){//Lensing of Lens by source star
   l.Dl=Dist0*KP-fabs(x1);//[m]
   s.Ds=Dist0*KP;//[m]
   l.Dls=fabs(x1);//[m]
   proj=double(l.Dl/s.Ds);
   l.RE =sqrt(4.0*G*Msun*s.mass)*sqrt(l.Dls*proj)/velocity+1.0e-50;
   s.ros=fabs(l.RBH*Rsun*proj/l.RE); 
   SourceA=double(M_PI*s.ros*s.ros*(1.0-0.0/3.0)/(l.dx*l.dy));
   u=fabs(disp/l.RE);
   l.xsc=double(-y1/l.RE);  
   l.ysc=double(-z1/l.RE);
   if(s.ros>1.0) ffl=s.ros;
   else          ffl=  1.0;
   if(u<float(25.0*ffl)){
   self=2;
   if(Flag!=2){dt0=dt/35.0; Flag=2; if(dt0>cadence) dt0=double(cadence);}  
   if(s.ros>100.0){//Valerio_Magnification
   if(u<s.ros){Astar=double(1.0+2.0/s.ros/s.ros);        }
   else       {Astar=double(u*u+2.0)/sqrt(u*u*(u*u+4.0));}}
   else{vbb.a1=0.0; Astar=vbb.ESPLMag2(u,s.ros);}
   FiniteLens(s,l,double(s.mass),double(s.Rstar),double(0.0),double(u));
   finl=   double(l.num1/SourceA);
   Astar2= double(l.num0/SourceA);}}
   if(self==0) dt0=dt; 
   
   
   if(nstep%50==0){  
   cout<<"Distance "<<Dist0<<"\t blending:  "<<s.blend[6]<<endl;
   cout<<"nstep:  "<<nstep<<"\t dt0: "<<dt0/dt<<"\t period  "<<l.period<<endl;
   cout<<"self: "<<self<<"\t ro_star: "<<s.ros<<"\t u/ros: "<<u/s.ros<<endl;
   cout<<"A_VBB:  "<<Astar<<"\t A_IRS: "<<Astar2<<"\t FinL: "<<finl<<endl;
   cout<<"num0:  "<<l.num0<<"\t num1: "<<l.num1<<"\t sourceA: "<<SourceA<<endl;
   cout<<"u:  "<<u<<"\t RE:   "<<l.RE/(s.Rstar*Rsun)<<"\t inc(deg):  "<<l.inc*RA<<endl;
   cout<<"semi/Rsun: "<<l.a/Rsun<<"\t tim/period: "<<tim/l.period<<"\t x1: "<<x1/l.a<<endl;
   cout<<"*********************************************************"<<endl;}
   if((x1<-0.01 and fabs(phase)>M_PI/2.0) or l.RE<-0.01 or s.ros<-0.01 or dis<-0.01 or x1>dis or disp<-0.01 or 
   phase<-0.00001 or phase>float(M_PI*1.01) or s.limb>1.01 or Astar<0.9 or l.num0<0.0 or s.limb<0.0){ 
   cout<<"ERROR    x1:  "<<x1<<"\t phase: "<<phase*180.0/M_PI<<"\t ros:  "<<s.ros<<endl;
   cout<<"l.RE:    "<<l.RE<<"\t dis:  "<<dis<<"disp:  "<<disp<<endl;
   cout<<"u:  "<<u<<"\t Astar:  "<<Astar<<"\t limb:  "<<s.limb<<endl; int yye; cin>>yye;}
   
   
   fprintf(film,"%.11lf   %.9lf   %.9lf  %.9lf  %.7lf  %.8lf  %.8lf  %.8lf  %d\n",
   tim, Astar, Astar2, finl, l.RE/Rsun, s.ros, u/s.ros, disp/l.a, self);//9
   }//time loop
   fclose(film);
}   
   
   
   base=double(s.Map[6]-2.5*log10(l.ratio+1.0));//W149 Roman 
   cout<<"base:  "<<base<<"\t Map[6]:  "<<s.Map[6]<<"\t ratio:  "<<l.ratio<<endl;
   cout<<"tp:  "<<l.tp<<"\t period:  "<<l.period<<endl;
 
 
 
   distr0=fopen(filenam0,"a+"); 
   distr1=fopen(filenam1,"a+"); 
   fprintf(distr0,
   "%d  %d  %.5lf  %.5lf   "///4
   "%d  %.6lf  %.6lf  %.6lf  %.8lf  %.3lf  %.4lf  %.4lf  %.4lf  %.4lf  %.4lf  %.4lf  "//16
   "%.6lf  %.6lf  %.6lf  %.5lf  %.5lf  %.8lf  "//22
   "%.5lf  %.5lf  %.6lf  %.7lf  %.8lf  %.4lf  %.8lf   %.5lf \n",//30
   count, Flags, s.lat, s.lon,///4
   s.num, Dist0,s.mass, s.Rstar, rc.lumiS, s.Teff, s.Logg, s.limb, s.Map[6], s.Mab[6], s.Ai[6],s.metal,//16 WD
   l.MBH, l.RBH, l.Teff, l.age, Roche/(s.Rstar*Rsun), rc.lumiL,//22 NS
   l.inc*RA, l.tet*RA, l.ecen, l.period, log10(l.a/(s.Rstar*Rsun)), l.tp, l.ratio, base);//30
   for(int i=0; i<M; ++i){
   fprintf(distr1,"%d  %d  %.5lf  %5lf  %.8lf  %.5lf  %.5lf  %.5lf\n",
   count,i,s.Mab[i],s.Map[i],s.blend[i], s.nsbl[i], s.magb[i], s.Ai[i]);}
   fclose(distr0);      
   fclose(distr1);      
   cout<<"=============================================================="<<endl;
   cout<<"Count:  "<<count<<endl;
   cout<<"latit:  "<<s.lat<<"\t longt: "<<s.lon<<"\t nstep:  "<<nstep<<endl;
   cout<<"l.dx:   "<<l.dx<<"\t l.dy:  "<<l.dy<<endl;
   cout<<"inc:    "<<l.inc*RA<<"\t  teta(deg):  "<<l.tet*RA<<"\t dt:  "<<dt<<endl;
   cout<<"l.Mab:  "<<l.Mab[2]<<"\t l.Map: "<<l.Map[2]<<"\t ratio:  "<<l.ratio<<endl;
   cout<<"s.Mab:  "<<s.Mab[2]<<"\t s.Map: "<<s.Map[2]<<"\t period: "<<l.period<<endl;
   cout<<"l.MBH:  "<<l.MBH<<"\t l.RBH/Rsun: "<<l.RBH<<"\t semi/Rsun: "<<l.a/Rsun<<endl;
   cout<<"mass:   "<<s.mass<<"\t s.Rstar:  "<<s.Rstar<<endl;
   cout<<"l.a/AU: "<<l.a/AU<<"\t ecen:  "<<l.ecen<<endl;
   cout<<"=============================================================="<<endl;
   cout<<"base:  "<<base<<"\t Map[6]:  "<<s.Map[6]<<"\t ratio:  "<<l.ratio<<endl;
   cout<<"tp:  "<<l.tp<<"\t period:  "<<l.period<<endl;
   //int rre;    cin>>rre;  
   
   
   }     
   fclose(_randStream);
   return(0);
}
///HHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHH
void Magtran(magnit & ma,  double G, double GBP, double GRP, double metal, double age){
   //https://gea.esac.esa.int/archive/documentation/GDR2/Data_processing/chap_cu5pho/sec_cu5pho_calibr/ssec_cu5pho_PhotTransf.html
   //https://www.sdss3.org/dr8/algorithms/sdssUBVRITransform.php
   
   int h,g, k1, k2, uui; 
   double t=double(GBP-GRP); 
   ma.mr=-1.0*(-1.0*G-0.12879+0.24662*t-0.027464*t*t-0.049465*t*t*t)+RandN(0.066739, 2.5); //checked
   ma.mi=-1.0*(-1.0*G-0.29676+0.64728*t-0.10141*t*t)+                RandN(0.098957, 2.5);//checked
   ma.mg=-1.0*(-1.0*G+0.13518-0.46245*t-0.25171*t*t+0.021349*t*t*t) +RandN(0.16497, 2.5);//checked    
   ma.V= -1.0*(-1.0*G-0.01760-0.006860*t-0.1732*t*t)+                RandN(0.045858, 2.5);//checked
   ma.R= -1.0*(-1.0*G-0.003226+0.3833*t-0.1345*t*t)+                 RandN(0.04840, 2.5);//checked  
   ma.I= -1.0*(-1.0*G+0.02085+0.7419*t-0.09631*t*t)+                 RandN(0.04956, 2.5);//checked
   ma.Ks=-1.0*(-1.0*G-0.1885+2.092*t-0.1345*t*t)+                    RandN(0.08281, 2.5);//checked 
   ma.H= -1.0*(-1.0*G-0.1621+1.968*t-0.1328*t*t)+                    RandN(0.07103, 2.5);//checked  
   ma.J= -1.0*(-1.0*G-0.01883+1.394*t-0.07893*t*t)+                  RandN(0.05246, 2.5);//checked  
   ma.mz=-1.0*(-1.0*ma.mr+1.72*(ma.R-ma.I)-0.41)+RandN(0.03, 2.5);///checked
   ma.Bb= (ma.mg-ma.mr)*0.98+0.22+ma.V+RandN(0.04, 2.5);//checked    
   ma.mu=(ma.Bb-ma.mg-0.15)/0.20+ ma.mg+ RandN(0.01, 2.5);///metal poor and old stars checked 
   ma.w149=float(ma.H+ma.J+ma.Ks*0.95)/3.0;  

   h=-1; 
   if(metal<ma.Metal[0] or metal==ma.Metal[0]) h=0; 
   else if(metal>ma.Metal[nmet-1] or metal==ma.Metal[nmet-1]) h=nmet-1;
   else{ 
   for(int i=1; i<nmet; ++i){
   if((metal-ma.Metal[i-1])*(metal-ma.Metal[i])<0.0 or metal==ma.Metal[i-1]){h=int(i-1); break;}}}

   
   g=-1;    
   k1=int(ma.count[h]);   
   k2=int(ma.count[h]+ma.number[h]);
   if(age<ma.Age[k1] or age==ma.Age[k1])  g=k1; 
   else if(age>ma.Age[k2-1] or age==ma.Age[k2-1]) g=int(k2-1); 
   else{
   for(int k=k1+1; k<k2; ++k){
   if(ma.Age[k-1]>ma.Age[k] or ma.mm[k-1]!=ma.mm[k]){
   cout<<"Bad error: Age[k-1]: "<<ma.Age[k-1]<<"\t Age[k]: "<<ma.Age[k]<<endl; 
   cout<<"mm[k-1]:"<<ma.mm[k-1]<<"\t mm[k]"<<ma.mm[k]<<endl; cin>>uui;} 
   if((age-ma.Age[k-1])*(age-ma.Age[k])<0.0  or  age==ma.Age[k-1]){g=int(k-1);   break;}}}
   
   
   if(g<0 or g>(YZ-1)or g<k1 or g>k2 or k1==k2 or k1>k2 or k1<0 or k2>(YZ-1)or ma.mm[k1]!=ma.mm[k2-1]or ma.number[h]==0 or h<0 or h>69){
   cout<<"ERROR4: k1: "<<k1<<"\t k2: "<<k2<<"\t h: "<<h<<"\t count[h]: "<<ma.count[h]<<"\t number[h]: "<<ma.number[h]<<endl; 
   cout<<"age: "<<age<<"\t Age[k1]: "<<ma.Age[k1]<<"\t Age[k2-1]: "<<ma.Age[k2-1]<<endl; 
   cout<<"ERROR1 h: "<<h<<"\t metal: "<<metal<<endl; 
   cout<<"metal[k1]: "<<ma.mm[k1]<<"\t metal[k2-1]: "<<ma.mm[k2-1]<<endl; 
   cout<<"g:"<<g<<"\t age:"<<age<<"\t metal: "<<metal<<endl; cin>>uui;} 
  
   ma.my= double(ma.B[g]+ma.M[g]*ma.mz);  
}
///HHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHH
double NSTeff(RatioCal & rc, double age){

   double Teff=-1.0, shib;  

   if(age<=rc.age[0])    Teff=rc.tef[0];
   
   else if(age>=rc.age[NTe-1]){
   shib=double(rc.tef[NTe-1]-rc.tef[NTe-2])/(rc.age[NTe-1]-rc.age[NTe-2]);  
   Teff=rc.tef[NTe-1]+shib*(age-rc.age[NTe-1]);  }
   else{
   for(int i=1; i<NTe; ++i){
   if((age-rc.age[i])*(age-rc.age[i-1])<=0.0){
   shib=double(rc.tef[i]-rc.tef[i-1])/(rc.age[i]-rc.age[i-1]);  
   Teff=rc.tef[i-1]+shib*(age-rc.age[i-1]); 
   break;}}}
   if(Teff<0.0 or Teff>7.5 or Teff<3.0){
   cout<<"Error Teff:  "<<Teff<<"\t age:  "<<age<<endl; int uue; cin>>uue;} 
   return( pow(10.0,Teff)); 
}
///HHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHH
void Ratio(RatioCal & rc,double tef1, double rs1, double tef2, double rs2){
   double f1=0.0, f2=0.0, fsun=0.0;  
   for(int i=1; i<Nl; ++i){
   fsun+=Fplank(rc.wave[i],Tefsun)*rc.throu[i]*(rc.wave[i]-rc.wave[i-1]);//Sun  
   f1  +=Fplank(rc.wave[i],  tef1)*rc.throu[i]*(rc.wave[i]-rc.wave[i-1])*rs1*rs1;//WD
   f2  +=Fplank(rc.wave[i],  tef2)*rc.throu[i]*(rc.wave[i]-rc.wave[i-1])*rs2*rs2;}//NS 
   rc.lumiL=double(f2/fsun);//NS 
   rc.lumiS=double(f1/fsun);//WD   
}
///HHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHH
double Fplank(double wav, double Ts){
   wav=wav*pow(10.0,-9.0);
   double con=Hplank*velocity/(KBol*Ts*wav); 
   return(fabs(2.0*Hplank*velocity*velocity*pow(wav,-5.0)/(exp(con)-1.0)) );
}
///HHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHH
double LimbF(limbD & li, double tstar, double logg){
    int num=-1,num2=-1,i;double distm, dist;
    
    if(logg>li.Logg[Nli-1])   num=int(Nli-1); 
    else if(logg<li.Logg[0])  num=0;  
    else{
    for(int j=1; j<Nli; ++j){
    if(double((logg-li.Logg[j])*(logg-li.Logg[j-1]))<=0.0){num=int(j-1); break;}}}

    distm=100000000.0; 
    for(int j=-20; j<20; ++j){
    i=int(num+j);
    if(i>=0 and i<Nli){
    dist=sqrt(pow(tstar-li.Tef[i],2.0)+pow(logg-li.Logg[i],2.0)); 
    if(dist<distm){distm=dist;  num2=i;}}}
    
    
    if(num<0 or num2<0 or num>=Nli or num2>=Nli or li.Limb[num2]<0.0 or 
    li.Limb[num2]>1.0 or fabs(tstar-li.Tef[num2])>2500){
    cout<<"Error num: "<<num<<"\t  num2:  "<<num2<<endl;  
    cout<<"TeffC:    "<<li.Tef[num2]<<"\tLoggC:  "<<li.Logg[num2]<<endl;
    cout<<"Tstar:   "<<tstar<<"\t logg:  "<<logg<<endl;  
    int yye;  cin>>yye;}
    
    cout<<"Tstar:   "<<tstar<<"\t       logg:  "<<logg<<endl;
    cout<<"TeffC:   "<<li.Tef[num2]<<"\tLoggC: "<<li.Logg[num2]<<endl;
    cout<<"limb_Drakening:   "<<li.Limb[num2]<<"\tnum2: "<<num2<<endl;
    cout<<"****************************************************"<<endl;
    return(li.Limb[num2]);  
}
///HHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHH
double Kepler(double phi, double ecen){  
    double ksi=0;   
    double term, term0;  
    phi=double(phi*RA); 
    while(phi>360.0) phi=phi-360.0; 
    while(phi<0.0)   phi=phi+360.0;      
    if(phi>180)      phi=double(phi-360.0);
    if(phi<-181.0 or phi>181.0){ 
    cout<<"Error :  Phi:  "<<phi<<"\t ecent:  "<<ecen<<endl;   int yye;  cin>>yye;}
    phi=double(phi/RA);
    ksi=phi; 
    for(int i=1; i<NB; ++i){
    term= Bessel(i,i*ecen)*sin(i*phi)*2.0/i;  
    ksi+=term; 
    if(i==1) term0=fabs(term); 
    if(fabs(term)<double(thre*term0) and i>5)  break;}        
    return(ksi); 
}    
///############################################################################
double RandN(double sigma, double nn){
   double rr,f,frand;
   do{
   rr=RandR(-sigma*nn , sigma*nn);///[-N sigma: N sigma]
   f= exp(-0.5*rr*rr/(sigma*sigma));
   frand=RandR(0.0,1.0);
   }while(frand>f);
   return(rr);
}
///############################################################################
double RandR(double down, double up){
   double p =(double)rand()/((double)(RAND_MAX)+(double)(1.0));
   return(p*(up-down)+down);
}
///############################################################################
double Fluxlimb(double limb, double rstar){
    return( double(1.0-limb*(1.0-sqrt(fabs(1.0-rstar*rstar)))) );
}
///############################################################################
double Bessel(int n,double x){
    double j1=0.00000001,tet;
    int kmax=10000;
    for(int k=0; k<kmax; ++k){
    tet=double(k*M_PI/kmax);
    j1+=double(M_PI/kmax/1.0)*cos(n*tet-x*sin(tet)); }
    return(j1/M_PI);
}    
///#############################################################################
void FiniteLens(source & s, lens & l, double lmass, double lradius, double limbs, double u){
    double diss, mu, Fsour, lim1, lim2, x, y;  
    l.num0=0.0; l.num1=0.0;
    lim1=double(u-s.ros-sqrt((u-s.ros)*(u-s.ros)+4.0))/2.0-s.ros;///negative[RE]
    lim2=double(u+s.ros+sqrt((u+s.ros)*(u+s.ros)+4.0))/2.0+s.ros;//positive[RE]
    l.xsc=u;
    l.ysc=0.0;
    for(x=lim1; x<=lim2;  x=x+l.dx){
    for(y=0.0;  y<=double(1.0+2.5*s.ros); y=y+l.dy){
    l.xi=double(x*l.RE);//meter 
    l.yi=double(y*l.RE);//meter    
    LensEq2( s, l, lmass, lradius);
    diss=sqrt((l.xsi-l.xsc)*(l.xsi-l.xsc)+(l.ysi-l.ysc)*(l.ysi-l.ysc));//##[RE]
    if(diss<s.ros or diss==s.ros){
    mu=sqrt(fabs(1.0-diss*diss/(s.ros*s.ros)));   
    Fsour=1.0-limbs*(1.0-mu);//-s.limb2*(1.0-mu)*(1.0-mu); 
    l.num0+=Fsour*2.0;//area_of_images
    if(l.flag<1) l.num1+=Fsour*2.0;//part of images' area occultated
    if(Fsour<0.0 or mu>1.0 or s.ros<=0.0 or diss<0.0 or l.flag<0){ 
    cout<<"diss:  "<<diss<<"\t ros:  "<<s.ros<<"\t mu:  "<<mu<<"\t Fosour:  "<<Fsour<<endl;
    cout<<"num0:  "<<l.num0<<"\t num1:  "<<l.num1<<"\t flag: "<<l.flag<<endl; 
    cout<<"xsi:  "<<l.xsi<<"\t xsc:  "<<l.xsc<<endl;
    cout<<"ysi:  "<<l.ysi<<"\t ysc:  "<<l.ysc<<endl;  int uue;    cin>>uue; }
    }}}  
} 
//////#########################################################################
void LensEq2(source & s , lens & l, double lmass, double lradius){
    l.flag=-1; 
    double b, tanb, beta, xs0, ys0, d2, angle, tant, ttm;  
    
    b=    sqrt(l.xi*l.xi+l.yi*l.yi)+1.0e-50;//Impact parameter[m]
    angle=fabs(4.0*G*lmass*Msun/(velocity*velocity*b));//#radian  
    tant= double(b/l.Dl);
    ttm=  double(tan(angle)-tant)/(1.0+tan(angle)*tant );//tan(alfa-teta)
    tanb=tant-(tant + ttm)*l.Dls/s.Ds;
        
    beta= double(tanb*s.Ds);//#[m] in lens plane
    l.xsi=double(beta*l.xi/b)/l.RE;//[RE]
    l.ysi=double(beta*l.yi/b)/l.RE;//[RE]
    d2=   double(b*b/(l.RE*l.RE)); 
    xs0=  double(l.xi/l.RE-l.xi/l.RE/d2);
    ys0=  double(l.yi/l.RE-l.yi/l.RE/d2);
    /*
    if(double(angle*180.0/M_PI)>10.0 or fabs(l.xsi-xs0)>2.1 or fabs(l.ysi-ys0)>2.1){
    cout<<"new xs:  "<<l.xsi<<"\t ys:   "<<l.ysi<<endl;
    cout<<"old xs0: "<<xs0<<"\t   ys0: "<<ys0<<endl;
    cout<<"alpha: "<<angle*180.0/M_PI<<"\t b: "<<b<<endl;
    cout<<"xi/RE:  "<<l.xi/l.RE<<"\t yi/RE:  "<<l.yi/l.RE<<endl;
    cout<<"Dls:  "<<l.Dls<<"\t Ds(KP):  "<<s.Ds/KP<<"\t Dls/Ds "<<l.Dls/s.Ds<<endl;
    cout<<"lmass:  "<<lmass<<"\t lradius:  "<<lradius<<endl;
    cout<<"RE/Rstar: "<<l.RE/(lradius*Rsun)<<"\t Delta:  "<<fabs(tan(angle)-angle)<<endl;
    cout<<"tanb:  "<<tanb<<"\t tant:   "<<tant<<endl;} */
    //int yye; cin>>yye;}
    if(b<double(lradius*Rsun) or b==(lradius*Rsun)) l.flag=0;///##Occultation
    else                                             l.flag=1;
    //cout<<"LENSEQ xsi:  "<<l.xsi<<"\t xsc:  "<<l.xsc<<endl;
    //cout<<"ysi:  "<<l.ysi<<"\t ysc:  "<<l.ysc<<endl;
}
///############################################################################
int Extinction(extinc & ex,  double lon, double lat ){

   double sig,Lon,Lat;
   int uue, flag=0;
   if(lon<0.0){ sig=-1.0;cout<<"Strange!!!!longtitude is negative: lon "<<lon<<endl; cin>>uue;}
   else sig=1.0;
   double delt=fabs(lon)-floor(fabs(lon));

   if(delt>1.0 or delt<0.0){cout<<"ERROR longtitude: delt: "<<delt<<"\t lon: "<<lon<<endl;  cin>>uue; }
   else if(delt<0.25) Lon=(floor(fabs(lon))+0.00)*sig;
   else if(delt<0.50) Lon=(floor(fabs(lon))+0.25)*sig;
   else if(delt<0.75) Lon=(floor(fabs(lon))+0.50)*sig;
   else               Lon=(floor(fabs(lon))+0.75)*sig;
   if(fabs(lon)<0.24999999)      Lon=360.00;
   if(fabs(lon-360.0)<0.2499999) Lon=360.00;

   if(lat<0.0) sig=-1.0;
   else sig=1.0;
   delt=fabs(lat)-floor(fabs(lat));
   if(delt>1.0 or delt<0.0) {cout<<"ERROR latitude: delt: "<<delt<<"\t lon: "<<lat<<endl;  cin>>uue;}
   else if(delt<0.25)  Lat=(floor(fabs(lat))+0.00)*sig;
   else if(delt<0.50)  Lat=(floor(fabs(lat))+0.25)*sig;
   else if(delt<0.75)  Lat=(floor(fabs(lat))+0.50)*sig;
   else                Lat=(floor(fabs(lat))+0.75)*sig;   
   if(fabs(Lon)<0.2499999) Lon=360.00; 
   if(Lat==-0.00)  Lat=0.00;
   if(fabs(Lon)<0.24999999)    Lon=360.00;
   cout<<"Lon:    "<<Lon<<"\t     Lat:  "<<Lat<<endl;
     
   char filename[40];
   FILE *fpd;
   sprintf(filename,"./files/Ext/%c%c%c%.2lf%c%.2lf.dat",'E','x','t',float(Lat),'_',float(Lon) );
   fpd=fopen(filename,"r");
   if(!fpd){
   cout<<"cannot open (extinction) file long : "<<Lon<<"\t latit: "<<Lat<<endl;
   //FILE *SD;
   //SD=fopen("./files/Ext/saved_direction.txt","r");
   //for(int i=0; i<64881; ++i) {
   //fscanf(SD,"%lf %lf \n",&latit,&lonti);
   //if(fabs(Lat-latit)<0.1 and fabs(Lon-lonti)<0.1){
   //cout<<"ERROR  long : "<<Lon<<"\t latit: "<<Lat<<endl;
   //cout<<"Saved: Latii: "<<latit<<"\t lonti: "<<lonti<<endl; cin>>uue;}}
   flag=-1;}
   else{
   flag=1;
   for(int i=0; i<100; ++i){
   fscanf(fpd,"%lf  %lf\n",&ex.dis[i],&ex.Extks[i]);////Just extinctin in [Ks-band]
   if(ex.dis[i]<0.2  or ex.dis[i]>50.0 or ex.Extks[i]<0.0){
   cout<<"dis: "<<ex.dis[i]<<"\t extI: "<<ex.Extks[i]<<"\t i: "<<i<<endl;
   cout<<"filename: "<<filename<<endl;  ex.Extks[i]=0.0;}}
   fclose(fpd);}
   //cout<<">>>>>>>>>>>>>>> END OF EXTINCTION FUNCTION <<<<<<<<<<<<<<<<<<"<<endl
   return(flag);
}
///############################################################################
void Disk_model(source & s, int numt)
{
   int flagf=0;
   double x,xb,yb,zb,r4,r2,rdi,Rb;
   double nnf=0.4/0.8;
   double mBarre;//stars/pc^3
   double Rx0, Ry0, Rz0,Rc,cp,cn,rhoE,rhoS;
   double alfa=12.89/RA;
   double xf,yf,zf,rho;
   double fd=1.0;//see the program mass_averaged.cpp. we do not apply any limitation
   double fb=1.0;//0.657066;////just stars brighter than V=11.5, but we change to consider all stars  
   double fh=1.0;//No limitation 
   double Rdd=2.17;//2.53;///2.17;
   double Rhh=1.33;//1.32;//1.33;
   double frac=0.05;//fraction of halo in the form of compact objects
   s.Romaxs=s.Nstart=s.Rostart=0.0;
   s.Romins=10000000000.0;
   char filename[40];
   FILE *fill;
   
   
   if(numt<10){
   flagf=1; 
   sprintf(filename,"./files/density/%c%d%c%.2lf%c%.2lf.dat",'D',numt,'_',s.lat,'_',s.lon);
   fill=fopen(filename,"w");
   if(!fill){cout<<"cannot open file longtitude : "<<s.lon<<"\t latitude: "<<s.lat<<endl;  exit(0);}}


   for(int i=1;i<Num;++i){


   s.Rostar0[i]=s.Rostari[i]=s.Nstari[i]=0.0;
   s.rho_disk[i]=s.rho_bulge[i]=s.rho_halo[i]=s.rho_ThD[i]=0.0;
   x=double(i*step);
   zb = sin(s.FI)*x;
   yb = cos(s.FI)*sin(s.TET)*x;
   xb = Dsun- x*cos(s.FI)*cos(s.TET);
   Rb=sqrt(xb*xb+yb*yb);
   double rsun= sqrt(zb*zb+ yb*yb+ xb*xb); 


///========== Galactic Thin Disk =====================
   for(int ii=0; ii<8; ++ii){
   rdi=Rb*Rb+zb*zb/(epci[ii]*epci[ii]);
   if(ii==0)     rho=exp(-rdi/25.0)-exp(-rdi/9.0);
   else if(ii>0) rho=exp(-sqrt(0.25+rdi/(Rdd*Rdd)))-exp(-sqrt(0.25+rdi/(Rhh*Rhh)));
   s.rho_disk[i]=s.rho_disk[i]+ rho0[ii]*corr[ii]*0.001*rho/d0[ii];}///Msun/pc^3
///=================================================


///========== Galactic Thick Disk =====================

  double rho00=1.34*0.001+3.04*0.0001;
  if(fabs(zb)<0.4) s.rho_ThD[i]=(rho00/0.999719)*exp(-(Rb-Dsun)/2.5)*(1.0-zb*zb/(0.4*0.8*(2.0+nnf)));
  else s.rho_ThD[i]=(rho00/0.999719)*exp(-(Rb-Dsun)/2.5)*exp(nnf)*exp(-fabs(zb)/0.8)/(1.0+0.5*nnf);///Msun/pc^3
///=================================================


///========== Galactic Stellar Halo=================
   rdi=sqrt(Rb*Rb+ zb*zb/(0.76*0.76));
   if( rdi <=0.5)  s.rho_halo[i]=frac*(0.932*0.00001/867.067)*pow(0.5/Dsun,-2.44);
   else            s.rho_halo[i]=frac*(0.932*0.00001/867.067)*pow(rdi/Dsun,-2.44);///Msun/pc^3
///=================================================



///========== Galactic bulge =====================
   xf = xb*cos(alfa) + yb*sin(alfa);
   yf =-xb*sin(alfa) + yb*cos(alfa);
   zf = zb;
   Rx0=1.46, Ry0=0.49, Rz0=0.39; Rc=3.43; cp=3.007;  cn=3.329;  mBarre=35.45/(3.84723);
   r4=pow(pow(fabs(xf/Rx0),cn)+pow(fabs(yf/Ry0),cn),cp/cn)+pow(fabs(zf/Rz0),cp);
   r4=pow(fabs(r4),1.0/cp);
   r2=sqrt(fabs(xf*xf+yf*yf));
   if(r2<=Rc) rhoS= mBarre*1.0/(cosh(-r4)*cosh(-r4));
   else       rhoS= mBarre*1.0/(cosh(-r4)*cosh(-r4))*exp(-4.0*(r2-Rc)*(r2-Rc));

   Rx0=4.44, Ry0=1.31, Rz0=0.80; Rc=6.83; cp=2.786; cn=3.917; mBarre=2.27/87.0;//85.3789;
   r4=pow(fabs(pow(fabs(xf/Rx0),cn)+pow(fabs(yf/Ry0),cn)),cp/cn)+pow(fabs(zf/Rz0),cp);
   r4=pow(r4,1.0/cp);
   r2=sqrt(fabs(xf*xf+yf*yf));
   if(r2<=Rc) rhoE= mBarre*exp(-r4);
   else       rhoE= mBarre*exp(-r4)*exp(-4.0*(r2-Rc)*(r2-Rc));
  s.rho_bulge[i]= fabs(rhoS)+fabs(rhoE);///Msun/pc^3

///==================================================================


s.Rostar0[i]=fabs(s.rho_disk[i])+fabs(s.rho_ThD[i])+fabs(s.rho_bulge[i])+fabs(s.rho_halo[i]);///[Msun/pc^3]
s.Rostari[i]=s.Rostar0[i]*x*x*step*1.0e9*(M_PI/180.0)*(M_PI/180.0);///[Msun/deg^2]
s.Nstari[i]= binary_fraction*(s.rho_disk[i]*fd/0.403445+s.rho_ThD[i]*fh/0.4542+s.rho_halo[i]*fh/0.4542+s.rho_bulge[i]*fb/0.308571);////[Nt/pc^3] 
s.Nstari[i]=s.Nstari[i]*x*x*step*1.0e9*(M_PI/180.0)*(M_PI/180.0);///[Ni/deg^2]
s.Nstart  +=  s.Nstari[i];///[Nt/deg^2]
s.Rostart += s.Rostari[i];///[Mt/deg^2]
if(s.Rostari[i]>s.Romaxs) s.Romaxs=s.Rostari[i];///source selection
if(s.Rostari[i]<s.Romins) s.Romins=s.Rostari[i];///source selection

  if(flagf>0)
  fprintf(fill,"%e %e %e %e  %e  %e %e\n",x,s.rho_disk[i],s.rho_bulge[i],s.rho_ThD[i],s.rho_halo[i],s.Rostar0[i],s.Nstari[i]);}
  if(flagf>0) fclose(fill);    
   cout<<"Nstart [Nt/deg^2]: "<<s.Nstart<<"\t Ro_star [Mass/deg^2]: "<<s.Rostart<<endl;
   cout<<">>>>>>>>>>>>>>>>>>>>>>>>> END OF DISK MODLE <<<<<<<<<<<<<<<<<<<<"<<endl;    
}
///############################################################################
double Interpol(double ds, extinc & ex)
{
  double F=-1.0;
  if(ds<ex.dis[0])        F=ex.Extks[0];
  else if(ds>=ex.dis[99]) F=ex.Extks[99];
  else{ 
  for(int i=0; i<99; ++i){
  if(ex.dis[i]>=ex.dis[i+1]){
  cout<<"ERROR dis[i]: "<<ex.dis[i]<<"\t disi+1: "<<ex.dis[i+1]<<endl;  int yye; cin>>yye; }
  if(ds>=ex.dis[i] and ds<ex.dis[i+1]){
  F = ex.Extks[i]+(ds-ex.dis[i])*(ex.Extks[i+1]-ex.Extks[i])/(ex.dis[i+1]-ex.dis[i]);
  break;}}}
  if(F==-1.0 or F<0.0){cout<<"ERROR big Extinction(ds): "<<F<<"\t ds: "<<ds<<endl; exit(0); }
  return(F);
}
///############################################################################
void blending(source & s, extinc & ex, CMD & cm){

    double Mab[M], Map[M], Ai[M];
    double maxnb=-10.0;  
    double rho, Ds, rf, Av; 
    int struc, num, nums; 
    
    for(int i=0; i<M; ++i){
    s.Fluxb[i]=0.0;
    s.nsbl[i]=fabs(s.Nstart*pow(FWHM[i]*0.5,2)*M_PI/(3600.0*3600.0));
    s.nsbl[i]+=RandN(sqrt(s.nsbl[i]),2.0);
    if(s.nsbl[i]<=1)   s.nsbl[i]=1.0;
    if(s.nsbl[i]>maxnb) maxnb=s.nsbl[i];}
  
  
    for(int k=1; k<=int(maxnb+0.000000034756346-1.0); ++k){///because one of them is the source  star  
    do{
    nums=int(RandR(5.0,Num-5.0));
    rho=RandR(s.Romins , s.Romaxs); 
    Ds=double(nums*step);
    }while(rho>s.Rostari[nums] or Ds<0.0 or Ds>MaxD);///distance larger than 50.0
    rf=RandR(0.0, s.Rostar0[nums]); 
    if(rf<= s.rho_disk[nums])                    struc=0;///thin disk
    else if(rf<=(s.rho_disk[nums]+s.rho_bulge[nums])) struc=1;/// bulge structure
    else if(rf<=(s.rho_disk[nums]+s.rho_bulge[nums]+s.rho_ThD[nums])) struc=2;///thick disk
    else if(rf<=(s.rho_disk[nums]+s.rho_bulge[nums]+s.rho_ThD[nums]+ s.rho_halo[nums])) struc=3;///halo


    if(struc==0){num=int(RandR(0.0,N1-1.0)); for(int i=0; i<M; ++i){Mab[i]=cm.Mab_d[i][num];}}
    if(struc==1){num=int(RandR(0.0,N2-1.0)); for(int i=0; i<M; ++i){Mab[i]=cm.Mab_b[i][num];}}
    if(struc==2){num=int(RandR(0.0,N3-1.0)); for(int i=0; i<M; ++i){Mab[i]=cm.Mab_t[i][num];}}
    if(struc==3){num=int(RandR(0.0,N4-1.0)); for(int i=0; i<M; ++i){Mab[i]=cm.Mab_h[i][num];}}
    if(ex.flag>0)  Av=double(Interpol(Ds,ex)*Avks);
    else           Av=double(0.7*Ds); 
    if(Av<0.0)     Av=0.0;
    
    for(int i=0; i<M; ++i){
    Ai[i]=fabs(Av*AlAv[i])+RandN(Sigma[i],1.5);
    if(Ai[i]<0.0) Ai[i]=0.0;   
    Map[i]=double(Mab[i]+5.0*log10(Ds*100.0)+Ai[i]);
    if(s.nsbl[i]>=k) s.Fluxb[i]+=pow(10.0,-0.4*Map[i]);}}
}
///############################################################################
void read_cmd(CMD & cm)
{
    double metal;  
    FILE *fil1; 
    
    fil1=fopen("./files/CMDBESLSST09081402/Disk_Besan_LSST.dat","r"); 
    for(int i=0; i<N1; ++i){
    fscanf(fil1,"%lf %lf  %lf  %lf %lf %d  %lf  %lf %lf %lf  %lf  %lf %lf\n",
    &cm.mass_d[i],   &cm.age_d[i],    &metal,         &cm.tef_d[i],   &cm.rs_d[i],    &cm.cl_d[i], &cm.typ_d[i], 
    &cm.Mab_d[0][i], &cm.Mab_d[1][i], &cm.Mab_d[2][i],&cm.Mab_d[3][i],&cm.Mab_d[4][i],&cm.Mab_d[5][i]);}
    fclose(fil1);  
    
    
    fil1=fopen("./files/CMDBESLSST09081402/Bulge_Besan_LSST.dat","r"); 
    for(int i=0; i<N2; ++i){
    fscanf(fil1,"%lf %lf  %lf  %lf %lf %d  %lf  %lf %lf %lf  %lf  %lf %lf\n",
    &cm.mass_b[i], &cm.age_b[i], &metal, &cm.tef_b[i], &cm.rs_b[i], &cm.cl_b[i], &cm.typ_b[i], 
    &cm.Mab_b[0][i], &cm.Mab_b[1][i], &cm.Mab_b[2][i], &cm.Mab_b[3][i], &cm.Mab_b[4][i], &cm.Mab_b[5][i]);}
    fclose(fil1);  
   
    
    fil1=fopen("./files/CMDBESLSST09081402/DiskTh_Besan_LSST.dat","r"); 
    for(int i=0; i<N3; ++i){
    fscanf(fil1,"%lf %lf  %lf  %lf %lf %d  %lf  %lf %lf %lf  %lf  %lf %lf\n",
    &cm.mass_t[i], &cm.age_t[i], &metal, &cm.tef_t[i], &cm.rs_t[i], &cm.cl_t[i], &cm.typ_t[i], 
    &cm.Mab_t[0][i], &cm.Mab_t[1][i], &cm.Mab_t[2][i], &cm.Mab_t[3][i], &cm.Mab_t[4][i], &cm.Mab_t[5][i]);}
    fclose(fil1);  
    
 
    fil1=fopen("./files/CMDBESLSST09081402/Halo_Besan_LSST.dat","r"); 
    for(int i=0; i<N4; ++i){
    fscanf(fil1,"%lf %lf  %lf  %lf %lf %d  %lf  %lf %lf %lf  %lf  %lf %lf\n",
    &cm.mass_h[i], &cm.age_h[i], &metal, &cm.tef_h[i], &cm.rs_h[i], &cm.cl_h[i], &cm.typ_h[i], 
    &cm.Mab_h[0][i], &cm.Mab_h[1][i], &cm.Mab_h[2][i], &cm.Mab_h[3][i], &cm.Mab_h[4][i], &cm.Mab_h[5][i]);}
    fclose(fil1);  
    
}

