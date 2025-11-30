import numpy as np
import matplotlib as mpl
import pylab
from mpl_toolkits.mplot3d import Axes3D
from matplotlib import cm
from matplotlib.ticker import LinearLocator, FormatStrFormatter
import matplotlib.pyplot as plt
from matplotlib import rcParams
from matplotlib import gridspec
rcParams["font.size"] = 18
rcParams["font.family"] = "sans-serif"
rcParams["font.sans-serif"] = ["Computer Modern Sans"]
rcParams["text.usetex"] = True
rcParams["text.latex.preamble"] = r"\usepackage{cmbright}"
from matplotlib.ticker import FormatStrFormatter
from matplotlib.gridspec import GridSpec
from scipy.signal import savgol_filter
from scipy.ndimage import uniform_filter1d
from scipy.interpolate import make_interp_spline
from scipy import interpolate
from scipy.ndimage.filters import gaussian_filter1d
from matplotlib import colors


import warnings
warnings.filterwarnings('ignore')

###############################################################################

G=6.67384*np.power(10.,-11.0);#// in [m^3/s^2*kg].
velocity=299792458.0;##//velosity of light  m/s
Msun=1.98892*np.power(10.,30.0); ##//in [kg].
Rsun=6.9634*np.power(10.0,8.0); ##///solar radius [meter]
AU=  1.495978707*pow(10.0,11.0);
year   =float(365.2425)
Tobs   =float(62.0)
cadence=float(14.93/60.0/24.0) 
limbl=0.0
epsi=0.000000000000003465654        
        
        
Nw=int(123)
mew=np.zeros((Nw,2))
mew=np.loadtxt("./sigma_WFIRST.txt");


#nstar=0.059*(3000.0**3.0)*(21.0*np.pi/3600.0/180.0)**2.0
#print (nstar)
#input("Enter a number ")
    
###############################################################################

def tickfun(x,start,dd0):
    return((start+x*dd0))

###############################################################################

def ErrorRoman(magw):
    w1=-1;
    if(magw<=mew[0,0]):      w1=0;
    elif(magw>=mew[Nw-1,0]): w1=Nw-1;
    else:
        for i in range(Nw-1):
            if(float((magw-mew[i,0])*(magw-mew[i+1,0]))<0.0 or magw==mew[i,0] ): 
                w1=i
                break  
    if(w1<0):  
        print("Error:  magw, w1:  ",  magw, w1)
        input("Enter a number ")
    return( float(mew[w1,1]) ) 

################################################################################

nc=int(30)
nx=int(8)
direc="./files/"
Num=int(0)
fif=open(direc+"S_t.dat","a+")
fif.close() 

Nnext=int(69082) 

nsim=0.0; 
ndet=0.0
################################################################################

for ll in range(1):
    f1=open(direc+"C_{0:d}.dat".format(Num),"r")
    nf= sum(1 for line in f1)  
    par =np.zeros((nf,nc))
    par=np.loadtxt(direc+"C_{0:d}.dat".format(Num)) 
    mar=np.zeros((nf*7,nx))
    mar=np.loadtxt(direc+"D_{0:d}.dat".format(Num)) 
    
    Mabs=np.zeros((7));  Maps=np.zeros((7));  blen=np.zeros((7))
    nsbl=np.zeros((7));  Base=np.zeros((7));  Ext =np.zeros((7))
    a1=0.0;  a2=0.0 
    
    
    for i in range(nf):
        count,Flags, lat, lon, nums         =int(par[i,0]),par[i,1], par[i,2], par[i,3], par[i,4]
        Dist,mass,Rstar,Lumis, Teffs,Loggs  =par[i,5],par[i,6], par[i,7], par[i,8], par[i,9], par[i,10]
        limbs,maps,mabs,ext,metal, MBH      =par[i,11],par[i,12],par[i,13],par[i,14],par[i,15],par[i,16]
        RBH, Teffl, agel, Roche, Lumil, inc =par[i,17],par[i,18],par[i,19],par[i,20],par[i,21],par[i,22]
        teta,ecen,period,lsemi,tp,ratio,base=par[i,23],par[i,24],par[i,25],par[i,26],par[i,27],par[i,28], par[i,29]
        for j in range(7):
            count2, filt, Mabs[j],Maps[j],blen[j],nsbl[j],Base[j],Ext[j]=mar[int(i*7+j),:]
        
        if(count2!=count or filt!=j or abs(Maps[6]-maps)>0.01 or abs(mabs-Mabs[6])>0.01 or ratio>1.0  or 
        abs(base-maps+2.5*np.log10(1.0+ratio))>0.01 or nsbl[6]<1.0 or ecen>1.0 or 
        abs(maps-mabs-ext-5.0*np.log10(Dist*100)>0.01) or nums<0 or limbs>1.0 or ratio<0.0): 
            print("Error(0): ", count2, count, filt, j, Maps[6], maps, Mabs[6], mabs,  ratio, tp, period, base)
            print("Error:    ", nsbl[6], ecen, Dist, nums, limbs, ratio,  mabs+ext+5.0*np.log10(Dist*100.0)   )
            input("Enter a number   ")   
        
        
        fb=float(blen[6])     
        a1=1.000000/( 1.0+ratio)
        a2=   ratio/( 1.0+ratio)
        ntran=float(Tobs/(period+epsi))
        emt0 =ErrorRoman(  base)
        deltaA0=np.abs((np.power(10.0,-0.4*emt0)-1.0))
        
        snr=np.zeros((2));
        kin=np.zeros((2));         
        rol=np.zeros((2)); 
        dem=np.zeros((2));                 
        ros=np.zeros((2));  
        imp=np.zeros((2));
        dep=np.zeros((2));
        dur=np.zeros((2));
        nro=np.zeros((2));
        tim=np.zeros((2))-1.0; 
        flagd=np.zeros((2)) 
        
        nm=-1;  nk=0;  timm=0.0;  ea=-1; 
        l1=-1; l2=-1;    o1=-1;   o2=-1 
        ta1=-1;ta2=-1;  tb1=-1;  tb2=-1
        #######################################################################
        if(Flags>0  and count==Nnext):
            nsim+=1.0;   
            print("***************Count:  ", count, Flags)
            f2=open(direc+'M_{0:d}.dat'.format(int(count)))
            nm=int(len(f2.readlines()))  
            mod=np.zeros((nm,9))#tim, Astar, Astar2, finl, l.RE/Rsun, s.ros, u/s.ros, disp/l.a, self);//9 
            ast=np.zeros((nm,2)) 
            lef=np.zeros((nm,3)) 
            dat=np.zeros((nm,4))
            dat[:,0]=dat[:,0]-1.0
            mod=np.loadtxt(direc+'M_{0:d}.dat'.format(int(count)) )
            for j in range(nm):
                selfl=int(mod[j,8])
                if(selfl==1 and l1<0):  l1=int(j)
                if(selfl==1 and l1>=0): l2=int(j)
                if(selfl==2 and o1<0):  o1=int(j)
                if(selfl==2 and o1>=0): o2=int(j)
                if(selfl==1): 
                    ast[j,0]=fb*((mod[j,2]-mod[j,3])*a1+a2)+1.0-fb;#IRS_method Overal flux
                    ast[j,1]=fb*((mod[j,1]-mod[j,3])*a1+a2)+1.0-fb;#Valerio_model  Overal flux
                    lef[j,0]=fb*((1.0-mod[j,3])*a1+a2)+1.0-fb;#IRS_method, Occultation
                    lef[j,1]=fb*((mod[j,2]-0.0)*a1+a2)+1.0-fb;#IRS_method, Self_lensing
                    lef[j,2]=fb*((mod[j,1]-0.0)*a1+a2)+1.0-fb;#Valerio_method, Self_lensing 
                    nro[0]+=1.0
                    rol[0]+=float(RBH/(mod[j,4]+epsi))
                    emtt   =ErrorRoman(base-2.5*np.log10(ast[j,1]))  
                    dem[0]+=np.abs(np.power(10.0,-0.4*emtt)-1.0)*ast[j,1]
                elif(selfl==2):
                    ast[j,0]=fb*((mod[j,2]-mod[j,3])*a2+a1)+1.0-fb;#IRS_method   Overal flux
                    ast[j,1]=fb*((mod[j,1]-mod[j,3])*a2+a1)+1.0-fb;#Valerio_model Overal flux  
                    lef[j,0]=fb*((1.0-mod[j,3])*a2+a1)+1.0-fb;#IRS_method, Occultation
                    lef[j,1]=fb*((mod[j,2]-0.0)*a2+a1)+1.0-fb;#IRS_method, Self_lensing
                    lef[j,2]=fb*((mod[j,1]-0.0)*a2+a1)+1.0-fb;#Valerio_method, Self_lensing
                    nro[1] +=1.0  
                    rol[1] +=float(Rstar/(mod[j,4]+epsi))
                    emtt    =ErrorRoman( base-2.5*np.log10(ast[j,1]) ) 
                    dem[1] +=np.abs(np.power(10.0,-0.4*emtt)-1.0)*ast[j,1]
                else:
                    ast[j,0]=1.0; ast[j,1]=1.0;  lef[j,0]=1.0;  lef[j,1]=1.0;  lef[j,2]=1.0 
                if(selfl==1 and ta1<0  and abs(ast[j,1]-1.0)>=float(deltaA0*0.5)): ta1=int(j)#duration
                if(selfl==1 and ta1>=0 and abs(ast[j,1]-1.0)>=float(deltaA0*0.5)): ta2=int(j)
                if(selfl==2 and tb1<0  and abs(ast[j,1]-1.0)>=float(deltaA0*0.5)): tb1=int(j)
                if(selfl==2 and tb1>=0 and abs(ast[j,1]-1.0)>=float(deltaA0*0.5)): tb2=int(j)
                if(j>0.0 and mod[j,0]<=Tobs):
                    timm+=abs(mod[j,0]-mod[j-1,0]);  
                    if(timm>cadence):
                        timm  =float(timm-cadence)
                        Astar =float(ast[j,1])
                        maga  =float(base-2.5*np.log10(Astar))
                        emt   =ErrorRoman(maga)
                        deltaA=np.abs((np.power(10.0,-0.4*emt)-1.0)*Astar);
                        dat[nk,0]=float(mod[j,0])
                        dat[nk,1]=float(Astar + np.random.normal(0.0,deltaA,1)); 
                        dat[nk,2]=float(deltaA)
                        dat[nk,3]=int(mod[j,8])
                        nk+=1
                        if(Astar<0.0  or Astar>100 or deltaA<0 or maga<0 or emt<0.0):
                            print("Error(1): ", timm/cadence, Astar, deltaA, mod[j-1,0], mod[j,0], maga, emt, timm, nk)
                            print ("Base:    ", base, mod[j,8], count, emt0, maps, ratio, maps-2.5*np.log10(ratio+1.0))
                            input("Enter a number ")   
            print("Number of data", count, nk, np.mean(dat[:nk,0]), np.mean(dat[:nk,1]))
            print( np.mean(dat[:nk,2]), np.mean(dat[:nk,3]) )                 
            ###################################################################
            kin[0]=-1;  kin[1]=-1; 
            rol[0]=float(rol[0]/(nro[0]+epsi))  
            rol[1]=float(rol[1]/(nro[1]+epsi))
            if(nro[0]>0): dem[0]=float(dem[0]/(nro[0]+epsi)) 
            else:         dem[0]=deltaA0; 
            if(nro[1]>0): dem[1]=float(dem[1]/(nro[1]+epsi))
            else:         dem[1]=deltaA0;    
            if(l1>=0 and l2>=0):
                tim[0]=np.mean(np.abs(mod[l1:l2,0]))
                ros[0]=np.mean(np.abs(mod[l1:l2,5]))
                imp[0]= np.min(np.abs(mod[l1:l2,6]*mod[l1:l2,5]))
                dep[0]= np.abs(np.max(np.abs(ast[l1:l2,1]-1.0))/(dem[0]+epsi))## depth/error
                nm1=int(np.argmax(np.abs(ast[l1:l2,1]-1.0))+l1)
                if(ast[nm1,1]>=1.0):  kin[0]=0#self-lensing
                else:                 kin[0]=1#occultation
                snr[0]=float(np.sqrt(ntran*1.0)*dep[0])+1.0e-9
                if(ta1>=0 and ta2>=0): dur[0]=np.abs(mod[ta2,0]-mod[ta1,0])/(cadence+epsi)
            if(o1>=0 and o2>=0):       
                tim[1]=np.mean(np.abs(mod[o1:o2,0]))         
                ros[1]=np.mean(np.abs(mod[o1:o2,5]))  
                imp[1]= np.min(np.abs(mod[o1:o2,6]*mod[o1:o2,5]))
                dep[1]= np.abs(np.max(np.abs(ast[o1:o2,1]-1.0))/(dem[1]+epsi))
                nm2=int(np.argmax(np.abs(ast[o1:o2,1]-1.0))+o1)
                if(ast[nm2,1]>=1.0):  kin[1]=0#self-lensing
                else:                 kin[1]=1#occultation
                snr[1]=float(np.sqrt(ntran*1.0)*dep[1])+1.0e-9
                if(tb1>=0 and tb2>=0): dur[1]=np.abs(mod[tb2,0]-mod[tb1,0])/(cadence+epsi)            
            flagd[0]=0; flagd[1]=0
            if(snr[0]>=3.0 and ntran>=1.0 and dep[0]>=2.0 and dur[0]>=1.0):  flagd[0]=1; ea=0 
            if(snr[1]>=3.0 and ntran>=1.0 and dep[1]>=2.0 and dur[1]>=1.0):  flagd[1]=1; ea=1 
            if(flagd[0]>0 or flagd[1]>0):
                ndet+=1
                Stat=str(r"$\rm{Detectable};~\rm{SNR}=$")##+str(round(snr[ea],1)))
                col='g' 
            if(flagd[0]<1 and flagd[1]<1): 
                Stat=str(r"$\rm{Not}~\rm{detectable};~\rm{SNR}=$")##+str(round(0.5*(snr[0]+snr[1]),1)))
                col='r'                 
            if(l1>=0 and o1>=0 and (l2<0 or o2<0 or nm1<l1 or nm1>l2 or nm2<o1 or nm2>o2 or kin[0]<0 or kin[1]<0 or 
                dep[0]<0.0 or dep[1]<0) or deltaA0<0.0):   
                print("Big error, ", l1, l2, o1, o2, nm1, nm2, ta1, ta2, tb1, tb2 )
                print(deltaA0, dur, snr, rol, ros, dep, imp, kin)
                input("Enter a number(iiii)")
                
        fif=open(direc+"S_t.dat","a")## All simulated Flags=0  or 1
        test=np.zeros((nc+26))#56
        test[:nc]=par[i,:]
        test[nc:]=np.array([l1, l2, o1, o2,ros[0],ros[1], rol[0],rol[1], imp[0],imp[1], dep[0],dep[1], dur[0],dur[1], 
        snr[0],snr[1],kin[0],kin[1], flagd[0],flagd[1], ea, deltaA0,emt0, ntran, dem[0], dem[1]])
        np.savetxt(fif,test.reshape((-1,nc+26)),fmt="%d  %d  %.5f  %.5f  %d  %.6f  %.6f  %.6f  %.8f  %.3f  %.4f  %.4f  %.4f  %.4f  %.4f  %.4f %.6f  %.6f  %.6f  %.5f  %.5f  %.8f  %.5f  %.5f  %.6f  %.7f  %.8f  %.4f  %.8f   %.5f %d  %d  %d  %d  %.7f  %.7f  %.7f  %.7f  %.7f %.7f  %.9f  %.9f  %.9f  %.9f  %.5f  %.5f  %d  %d  %d  %d  %d  %.7f  %.7f  %.5f  %.7f  %.7f")
        fif.close()       
        #######################################################################\
        if(Flags>0 and count==Nnext and(l1<0 or o1<0 or(l1>=0 and l2>=0 and o1>=0 and o2>=0 and not(mod[l2,0]<mod[o1,0] or mod[o2,0]<mod[l1,0])))): 
            plt.cla()
            plt.clf()
            fig=plt.figure(figsize=(8,6))
            ax=fig.add_subplot(111)
            plt.plot(mod[:,0],lef[:,0],'r-.',label=r"$\rm{Finite}-\rm{Lens}$",lw=1.7)   
            plt.plot(mod[:,0],lef[:,2],'g--',label=r"$\rm{Self}-\rm{Lensing}(Valerio)$",lw=1.4)
            plt.plot(mod[:,0],ast[:,1],'k:', label=r"$\rm{Overall}-\rm{Flux}(Valerio)$",lw=1.4)
            plt.title(
            r"$M_{\rm{NS}}(M_{\odot})=$"+'{0:.1f}'.format(MBH)+
            r"$;~M_{\rm{WD}}(M_{\odot})=$"+'{0:.1f}'.format(mass)+
            r"$;~T(\rm{days})=$"+'{0:.1f}'.format(period)+
            r"$;~\log_{10}[\mathcal{F}]=$"+'{0:.1f}'.format(np.log10(ratio))+
            r"$;~m_{\rm{b}}(\rm{mag})=$"+'{0:.1f}'.format(base)+
            r"$;~i^{\circ}=$"+'{0:.2f}'.format(inc)+"\n"+
            r"$\Delta t(\rm{min})=$"+'{0:.2f},{1:.2f}'.format(dur[0]*cadence*24.0*60.0, dur[1]*cadence*24*60.0)+
            r"$;~\Delta\rm{F}/$"+r"${\sigma}_{\rm{A}}=$"+'{0:.1f},{1:.1f}'.format(dep[0], dep[1])+
            r"$;~\rho_{\star}=$"+'{0:.1f},{1:.1f}'.format(ros[0],ros[1])+
            r"$;~\rho_{\rm{l}}=$"+'{0:.2f},{1:.2f}'.format(rol[0],rol[1])+
            r"$;~u_{0}=$"+'{0:.1f},{1:.1f}'.format(imp[0],imp[1])+
            r"$;~tim=$"+'{0:.1f},{1:.1f}'.format(tim[0],tim[1]),fontsize=13.0,color='k')
            plt.xticks(fontsize=18, rotation=0)
            plt.yticks(fontsize=18, rotation=0)
            plt.xlabel(r"$\rm{time}(\rm{days})$", fontsize=18)
            plt.ylabel(r"$\rm{Normalized}~\rm{Flux}$",fontsize=18)
            legend=ax.legend(prop={"size":9},loc='best',frameon=True, fancybox = True,shadow=True,framealpha=0.5)
            legend.get_frame().set_facecolor('whitesmoke')
            dd=ax.legend(title=Stat+str(round(snr[0],1))+',~'+str(round(snr[1],1)) )
            plt.setp(legend.get_title(),color=col)
            fig=plt.gcf()
            fig.tight_layout()
            fig.savefig("./figs/Lighttot{0:d}.jpg".format(count), dpi=200)
        #######################################################################
        elif(count==Nnext and o1>=0 and l1>=0 and o2>=0 and l2>=0 and Flags>0 and (mod[l2,0]<mod[o1,0] or mod[o2,0]<mod[l1,0])):
            nml=int(np.argmax(lef[l1:l2,2])+l1)
            nmo=int(np.argmax(lef[o1:o2,2])+o1)
            sft=0.0
            if(mod[l2,0]<mod[o1,0]):
                lim= np.array([limbs,limbl])
                sft=-mod[o1,0]+mod[l2,0]; stat=1
                tt=[int(l1+(l2-l1)*0.1),nml,int(l1+(l2-l1)*0.85),int(l2),int(o1+(o2-o1)*0.15),int(nmo),int(o1+(o2-o1)*0.9)]
            elif(mod[o2,0]<mod[l1,0]):        
                ros=np.array([ros[1],ros[0]]);  imp=np.array([imp[1],imp[0]]); dep=np.array([dep[1],dep[0]]); 
                rol=np.array([rol[1],rol[0]]);  lim=np.array([limbl,limbs]);   dur=np.array([dur[1],dur[0]]);
                snr=np.array([snr[1],snr[0]]); 
                sft=-mod[o2,0]+mod[l1,0]; stat=2
                tt=[int(o1+(o2-o1)*0.1),nmo,int(o1+(o2-o1)*0.85),int(l1),int(l1+(l2-l1)*0.15),int(nml),int(l1+(l2-l1)*0.9)]
            else:  
                print(l1, l2, o1, o2, mod[l1,0], mod[l2,0], mod[o1,0], mod[o2,0], count)  
                print(mod[o2,8], mod[o1,8])                 
                input("Error: o1, o2, l1, l2 ")
            print("############### Limits:  ", l1, l2, o1, o2, Flags, nm, nml, nmo, tt)    
            labs=[str(round(mod[tt[0],0],2)),str(round(mod[tt[1],0],2)),str(round(mod[tt[2],0],2)), str('...'),
                  str(round(mod[tt[4],0],2)),str(round(mod[tt[5],0],2)),str(round(mod[tt[6],0],2))]
            ###################################################################    
            plt.clf()
            plt.cla()
            fig=plt.figure(figsize=(8,6))
            ax=fig.add_subplot(111)
            plt.plot(mod[l1:l2,0],lef[l1:l2,0],color='darkred',ls='-',lw=1.9)
            plt.plot(mod[l1:l2,0],lef[l1:l2,2],color='darkgreen',ls='--',lw=1.9)
            plt.plot(mod[l1:l2,0],ast[l1:l2,1],'k',ls='-.', lw=1.7)
            plt.plot(mod[o1:o2,0]+sft,lef[o1:o2,0],'r-',label=r"$\rm{Finite}-\rm{Lens}$",lw=1.9)   
            plt.plot(mod[o1:o2,0]+sft,lef[o1:o2,2],'g--',label=r"$\rm{Self}-\rm{Lensing}$",lw=1.9)
            plt.plot(mod[o1:o2,0]+sft,ast[o1:o2,1],'k-.', label=r"$\rm{Overall}-\rm{Flux}$",lw=1.5) 
            shift=0.0
            for j in range(nk):
                if(dat[j,3]==1 or dat[j,3]==2):
                    if(dat[j,0]>=mod[l1,0] and dat[j,0]<=float(mod[l2,0]+cadence)): shift=0;
                    elif(dat[j,0]>=mod[o1,0] and dat[j,0]<=float(mod[o2,0]+cadence)): shift=sft;
                    else: 
                        print("time: ", dat[:nk,0], dat[j,0], j, nk)
                        print(mod[l1:l2,0],  mod[o1:o2,0])
                        input("Data is out of the range")
                    plt.errorbar(dat[j,0]+shift,dat[j,1],yerr=dat[j,2],fmt=".",markersize=12,c='teal',ecolor='gray',elinewidth=0.3,capsize=0, alpha=0.7)
            plt.title(
            r"$M_{\rm{NS}}(M_{\odot})=$"+'{0:.1f}'.format(MBH)+
            r"$;~M_{\rm{WD}}(M_{\odot})=$"+'{0:.1f}'.format(mass)+
            r"$;~T(\rm{days})=$"+'{0:.1f}'.format(period)+
            r"$;~\log_{10}[\mathcal{F}]=$"+'{0:.1f}'.format(np.log10(ratio))+
            r"$;~m_{\rm{b}}(\rm{mag})=$"+'{0:.1f}'.format(base)+
            r"$;~i^{\circ}=$"+'{0:.2f}'.format(inc)+"\n"+
            r"$\Delta t(\rm{min})=$"+'{0:.2f}, {1:.2f}'.format(dur[0]*cadence*24*60.0,dur[1]*cadence*24*60.)+
            r"$;~\Delta\rm{F}/$"+r"${\sigma}_{\rm{A}}=$"+'{0:.1f}, {1:.1f}'.format(dep[0],dep[1])+
            r"$;~\rho_{\star}=$"+'{0:.1f}, {1:.1f}'.format(ros[0],ros[1])+
            r"$;~\rho_{\rm{l}}=$"+'{0:.1f}, {1:.1f}'.format(rol[0],rol[1])+
            r"$;~u_{0}=$"+'{0:.1f}, {1:.1f}'.format(imp[0],imp[1]),fontsize=13.0,color='k')
            if(stat==1): 
                plt.xlim(mod[l1,0], mod[o2,0]+sft)
                ticc=np.array([mod[tt[0],0],mod[tt[1],0],mod[tt[2],0],mod[tt[3],0],mod[tt[4],0]+sft,mod[tt[5],0]+sft,mod[tt[6],0]+sft])
            if(stat==2):  
                plt.xlim(mod[o1,0]+sft, mod[l2,0])
                ticc=np.array([mod[tt[0],0]+sft,mod[tt[1],0]+sft,mod[tt[2],0]+sft,mod[tt[3],0],mod[tt[4],0],mod[tt[5],0],mod[tt[6],0]])
            ax.set_xticks(ticc,labels=labs)
            rcParams['xtick.major.pad']='-3.0'
            plt.ylabel(r"$\rm{Normalized}~\rm{Flux}$",fontsize=20)
            plt.xlabel(r"$\rm{time}(\rm{days})$",fontsize=20)
            plt.xticks(fontsize=17, rotation=30)
            plt.yticks(fontsize=17, rotation=0)
            plt.legend(loc=1, prop={'size': 16})
            legend=ax.legend(prop={"size":8},loc='best',frameon=True, fancybox = True,shadow=True,framealpha=0.5)
            legend.get_frame().set_facecolor('whitesmoke')
            dd=ax.legend(title=Stat+str(round(snr[0],1))+',~'+str(round(snr[1],1)) )
            plt.setp(legend.get_title(),color=col)
            fig=plt.gcf()
            fig.tight_layout()  
            fig.savefig("./figs/LightCurveB{0:d}.jpg".format(count),dpi=200)
            ###################################################################    
            plt.clf()
            plt.cla()
            fig=plt.figure(figsize=(8,6))
            ax=fig.add_subplot(111)
            plt.plot(mod[l1:l2,0],lef[l1:l2,0],color='darkred',ls='-',lw=1.9)
            plt.plot(mod[l1:l2,0],lef[l1:l2,2],color='darkgreen',ls='--',lw=1.9)
            plt.plot(mod[l1:l2,0],ast[l1:l2,1],'k',ls='-.', lw=1.7)
            plt.plot(mod[o1:o2,0]+sft,lef[o1:o2,0],'r-',label=r"$\rm{Finite}-\rm{Lens}$",lw=1.9)   
            plt.plot(mod[o1:o2,0]+sft,lef[o1:o2,2],'g--',label=r"$\rm{Self}-\rm{Lensing}$",lw=1.9)
            plt.plot(mod[o1:o2,0]+sft,ast[o1:o2,1],'k-.', label=r"$\rm{Overall}-\rm{Flux}$",lw=1.5) 
            plt.title(
            r"$M_{\rm{NS}}(M_{\odot})=$"+'{0:.1f}'.format(MBH)+
            r"$;~M_{\rm{WD}}(M_{\odot})=$"+'{0:.1f}'.format(mass)+
            r"$;~T(\rm{days})=$"+'{0:.1f}'.format(period)+
            r"$;~\log_{10}[\mathcal{F}]=$"+'{0:.1f}'.format(np.log10(ratio))+
            r"$;~i^{\circ}=$"+'{0:.1f}'.format(inc)+"\n"+
            r"$\epsilon=$"+'{0:.2f}'.format(ecen)+
            r"$;~\Gamma=$"+'{0:.1f},~{1:.1f}'.format(lim[0],lim[1])+
            r"$;~\rho_{\star}=$"+'{0:.1f},~{1:.1f}'.format(ros[0],ros[1])+
            r"$;~\rho_{\rm{l}}=$"+'{0:.2f},~{1:.2f}'.format(rol[0],rol[1])+
            r"$;~u_{0}=$"+'{0:.1f},~{1:.1f}'.format(imp[0],imp[1]),fontsize=13.0,color='k')
            if(stat==1): 
                plt.xlim(mod[l1,0], mod[o2,0]+sft)
                ticc=np.array([mod[tt[0],0],mod[tt[1],0],mod[tt[2],0],mod[tt[3],0],mod[tt[4],0]+sft,mod[tt[5],0]+sft,mod[tt[6],0]+sft])
            if(stat==2):  
                plt.xlim(mod[o1,0]+sft, mod[l2,0])
                ticc=np.array([mod[tt[0],0]+sft,mod[tt[1],0]+sft,mod[tt[2],0]+sft,mod[tt[3],0],mod[tt[4],0],mod[tt[5],0], mod[tt[6],0]])
            ax.set_xticks(ticc,labels=labs)
            rcParams['xtick.major.pad']='-3.0'
            plt.ylabel(r"$\rm{Normalized}~\rm{Flux}$",fontsize=20)
            plt.xlabel(r"$\rm{time}(\rm{days})$",fontsize=20)
            plt.xticks(fontsize=17, rotation=30)
            plt.yticks(fontsize=17, rotation=0)
            legend=ax.legend(prop={"size":12},loc='best',frameon=True, fancybox = True,shadow=True)
            legend.get_frame().set_facecolor('whitesmoke')
            fig=plt.gcf()
            fig.tight_layout()  
            fig.savefig("./figs/LightCurveA{0:d}.jpg".format(count),dpi=200)
            ###################################################################
            print("==========================================================")    
            print("Information:  ")
            print(count, imp, rol, ros, snr,  kin, flagd,  dur,    dep/deltaA0) 
            print(ta1, ta2, tb1, tb2, l1, l2, o1, o2, base, emt0, deltaA0, ntran)
            print("Light curve is plotted ", count)
            print("==========================================================")    



###############################################################################            
print("Efficiecy:  ", float(ndet*100.0/nsim),  float(nsim*100.0/nf),    nsim,  ndet ,  nf)









