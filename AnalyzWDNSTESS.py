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
import warnings
warnings.filterwarnings('ignore')
###############################################################################
def tickfun(x, start, dd0):
    return((start+x*dd0) )
#==============================    
def ErrorTESS(maga):
    emt=-1.0;     
    if(maga<7.5):       emt=float(0.22*maga-5.850); 
    elif(maga<12.5):    emt=float(0.27*maga-6.225);  
    else:               emt=float(0.31*maga-6.725);    
    #emt=float(emt+np.random.normal(0.0,0.05,1))
    if(emt<-5.0): emt=-5.0 
    emt=np.power(10.0,emt)
    if(emt<0.00001 or emt>0.5 or maga<0.0):
        print("Error emt:  ", emt, maga); 
    return(emt); 
#==============================    
def findin(param,xar): 
    i1=-1
    nv=int(len(xar))
    for j1 in range(nv-1):  
        if(float((param-xar[j1])*(param-xar[j1+1]))<0.0 or param==xar[j1] ):
            i1=j1;  
            break
    if(i1<0 and param<=xar[0]):      i1=0
    if(i1<0 and param>=xar[nv-1]): i1=int(nv-1) 
    if(i1<0 or i1>int(nv-1)):  
        print("There is a problem i1<0: ", i1, param, xar, nv)
        input ("Enter a number")
    return(i1)  
    
    
#####################################################################################################################
####################################### Main Code    ################################################################
#####################################################################################################################
nc=int(54)
direc="./files/"
Tobs=float(2.0*13.7)## days
cadence=float(2.0/60.0/24.0)## days
col=['m','g']# Lensing(0); Occultation(1)
co=[]



f1=open(direc+"C_t.dat","r")
nf= sum(1 for line in f1)  
par =np.zeros((nf,nc))
pars=np.zeros((nf,nc))
pard=np.zeros((nf,nc))
par=np.loadtxt(direc+"C_t.dat") 
k=0;  
j=0;
nn=0
nself=0.0
necli=0.0
for i in range(nf):
    if(int(par[i,1])>0): nn+=1.0
    if(int(par[i,1])>0 and(par[i,30]>=0 or par[i,32]>=0)):## if l1>0 or o1>0
        pars[j,:]=par[i,:]  
        if(pars[j,49]>0): 
            print("One case found, ", pars[j,0])
            input("Enter a number ")
        if(par[i,48]>0 or par[i,49]>0):
            pard[k,:]=par[i,:]
            if(par[i,48]>0 and par[i,49]==0):   co.append(col[int(par[i,46])]);  nself+=1.0
            elif(par[i,48]==0 and par[i,49]>0): co.append(col[int(par[i,47])]);  necli+=1.0
            else:##both self-lensings were detectable
                if(par[i,40]>=par[i,41]):       co.append(col[int(par[i,46])]);  nself+=1.0
                else:                           co.append(col[int(par[i,47])]);  necli+=1.0
            k+=1
        j+=1    
print("*********************************************************************")        
print("\n\nDetection effciciency_total[\%]:  ",             float(k*100.0/nf))       
print("Detection effciciency from 1<T<27 &&Mag<16.5[\%]:  ", float(k*100.0/nn))       
print("Ratio of events with 1<T<27 && Mag<16.5 [\%]:  ", float(nn*100.0/nf)) 
print("NF,   nn,  j,   k", nf,  nn,  j,  k)
print ("Contribution of sel and eclipse:  ",  float(nself*100.0/k),    float(necli*100.0/k)   )
print ("inclination angle:  ", np.min(pard[:k,22]) ,    np.max(pard[:k,22])   )
print ("u0/rho*   :  ", np.min(pard[:k,38]) ,    np.max(pard[:k,38])   )
print ("rho*      :  ", np.min(pard[:k,34]) ,    np.max(pard[:k,34])   )
print ("durations:  ",  np.min(pard[:k,42]*cadence*24.0*60.0),   np.max(pard[:k,42]*cadence*24.0*60.0), np.mean(pard[:k,42]*cadence*24.0*60.0) )


print("*********************************************************************")        


#####################################################################################################################
#####################################################################################################################
fs=cadence*24.0*60.0
frac=(4.0*100.0*100.0*100.0/3.0)/(15.0*15.0*1000.0*1000.0*1.0*1000.0)

print("fraction of WD within 100 parsec:  ",  frac, frac*(10.0**10.0), 0.1*60000.)
#input("Enter a number ")
num0=pow(10.0,10.0)*0.05*frac#number of WD+NS 
prob=float(8.0*100.0/90.0)
num=num0*float(k/nf)*prob
fif2=open("./Table1.dat","w")
test= np.array([
np.mean(pars[:j,25]),   np.std(pars[:j,25]),   np.mean(pars[:j,22]),   np.std(pars[:j,22]), 
np.mean(pars[:j,16]),   np.std(pars[:j,16]),   np.mean(pars[:j,38]),   np.std(pars[:j,38]),
np.mean(pars[:j,42])*fs,np.std(pars[:j,42])*fs])
np.savetxt(fif2,test.reshape((-1,10)),fmt="$%.1f\pm%.1f$ & $%.2f\pm%.2f$ & $%.1f\pm%.1f$ & $%.1f\pm%.1f$ & $%.1f\p$%.1f$")

test= np.array([
np.mean(pard[:k,25]),   np.std(pard[:k,25]),   np.mean(pard[:k,22]),   np.std(pard[:k,22]), 
np.mean(pard[:k,16]),   np.std(pard[:k,16]),   np.mean(pard[:k,38]),   np.std(pard[:k,38]), 
np.mean(pard[:k,34]),   np.std(pard[:k,34]),
np.mean(pard[:k,42])*fs,np.std(pard[:k,42])*fs,
float(nn*100.0/nf), float(k*100.0/nn), prob ])
np.savetxt(fif2,test.reshape((-1,15)),
fmt="$%.1f\pm%.1f$ & $%.2f\pm%.2f$ & $%.1f\pm%.1f$ & $%.1f\pm%.1f$ &$%.1f\pm%.1f$ &$%.1f\pm%.1f$ & $%.2f$ &$%.2f$ &$%.2f$")
fif2.close()      



#####################################################################################################################
#######################################MASS NS Vs WD ################################################################
#####################################################################################################################
arx=np.array([0.5, 0.7,0.9, 1.1, 1.3, 1.5, 1.7,1.9])##Mass_NS_lens
ary=np.array([0.17,0.35, 0.50, 0.65, 0.80, 0.95, 1.10, 1.30])##Mass_WD_source
eff=np.zeros((len(arx),4))
for i in range(j):
    i1=findin(pars[i,16],arx);  eff[i1,0]+=1.0      
    i2=findin(pars[i,6], ary);  eff[i2,2]+=1.0
    if(pars[i,48]>0 or pars[i,49]>0):
        eff[i1,1]+=1.0
        eff[i2,3]+=1.0         
eff[:,1]=eff[:,1]/(eff[:,0]+1.0e-7)#Lens_mass   
eff[:,3]=eff[:,3]/(eff[:,2]+1.0e-7)#source_mass             



fig = plt.figure(figsize=(8,6))
gs = GridSpec(4,4)
ax_joint = fig.add_subplot( gs[1:4,0:3])
ax_marg_x = fig.add_subplot(gs[0,0:3])
ax_marg_y = fig.add_subplot(gs[1:4,3])
ax_joint.scatter(pars[:j,16],pars[:j,6],marker='o',c='k',s=13.5,label=r"$\rm{Simulated}~\rm{Events}$")
ax_joint.scatter(pard[:k,16],pard[:k,6],marker='*',c=co[:k],s=15,label=r"$\rm{Detectable}~\rm{Events}$")

ax_marg_x.hist(pars[:j,16],25,density=False,histtype='bar',ec='gray',facecolor='gray', alpha=0.8,rwidth=1.0)
ax_marg_x.hist(pard[:k,16],25,density=False,histtype='bar',ec='m',facecolor='m', alpha=0.8,rwidth=1.0)
y_vals=ax_marg_x.get_yticks()
ax_marg_x.set_yticklabels(['{:.2f}'.format(float(1.0*x*(1.0/j))) for x in y_vals]) 
ax2=ax_marg_x.twinx()
ax2.step(   arx,eff[:,1],where='pre',lw=1.5,linestyle='-',color="k")
ax2.scatter(arx,eff[:,1],marker="o",facecolors='k',edgecolors='gray',s=26.0)
plt.setp(ax2.get_yticklabels(), visible=False)

ax_marg_y.hist(pars[:j,6],25,density=False,histtype='bar',ec='gray',facecolor='gray',alpha=0.8,rwidth=1.0,orientation="horizontal")
ax_marg_y.hist(pard[:k,6],25,density=False,histtype='bar',ec='m',facecolor='m',alpha=0.8,rwidth=1.0,orientation="horizontal")
y_vals=ax_marg_y.get_xticks()
ax_marg_y.set_xticklabels(['{:.2f}'.format(float(1.0*x*(1.0/j))) for x in y_vals]) 
ax3=ax_marg_y.twiny()
ax3.step(   eff[:,3],ary,where='pre',lw=1.5,linestyle='-',color="k")
ax3.scatter(eff[:,3],ary,marker="o",facecolors='k',edgecolors='k',s=26.0)
plt.setp(ax3.get_xticklabels(), visible=False)


plt.setp(ax_marg_x.get_xticklabels(), visible=False)
plt.setp(ax_marg_y.get_yticklabels(), visible=False)
ax_joint.set_xlabel(r"$M_{\rm{NS}}(M_{\odot})$",fontsize=20)
ax_joint.set_ylabel(r"$M_{\rm{WD}}(M_{\odot})$",fontsize=20)
legend=ax_joint.legend(prop={"size":15}, loc='best' ,fancybox=True, shadow=True,framealpha=0.85)
legend.get_frame().set_facecolor('white')

fig=plt.gcf()
fig.tight_layout(pad=0.1)
fig.savefig("./HistoTESS/AMaps1a.jpg", dpi=200)
#print ("One plot ***************************************")
#print("*********************************************************************")        
#print (np.min(pars[:j,38]), np.max(pars[:j,38]) )




#####################################################################################################################
#######################################log(u0/rhos) Vs T#############################################################
#####################################################################################################################
arx=np.array([-1.5,-1.0, -0.7, -0.3, 0.0, 0.4, 0.8, 1.3])##log10(u0/rho*)
ary=np.array([1.5, 4.0, 6.5, 10.0, 14.0, 18.0, 22.0, 26.0])##period
eff=np.zeros((len(arx),4))

cl=[]
para1=np.zeros((j*2,2)); 
para2=np.zeros((k*2,2)); 
t1=0; t2=0; 
for i in range(j):
    if(pars[i,30]>0):#L1>0     
        para1[t1,:]=np.array([pars[i,38],pars[i,25]]); t1+=1
        if(pars[i,48]>0): 
            para2[t2,:]=np.array([pars[i,38],pars[i,25]]); 
            cl.append(col[int(pars[i,46])]); t2+=1
          


para1[:t1,0]=np.log10(para1[:t1,0])
para2[:t2,0]=np.log10(para2[:t2,0])         
for i in range(t1):
    i1=findin(para1[i,0],arx); eff[i1,0]+=1.0    
    i2=findin(para1[i,1],ary); eff[i2,2]+=1.0   
for i in range(t2):
    i1=findin(para2[i,0],arx); eff[i1,1]+=1.0    
    i2=findin(para2[i,1],ary); eff[i2,3]+=1.0       
eff[:,1]=eff[:,1]/(eff[:,0]+0.0000004361756)#log10(u0/rho*)
eff[:,3]=eff[:,3]/(eff[:,2]+0.0000004361756)#period             


fig = plt.figure(figsize=(8,6))
gs = GridSpec(4,4)
ax_joint = fig.add_subplot(gs[1:4,0:3])
ax_marg_x = fig.add_subplot(gs[0,0:3])
ax_marg_y = fig.add_subplot(gs[1:4,3])
ax_joint.scatter(para1[:t1,0],para1[:t1,1],marker='o',c='k',s=13.5)##,label=r"$\rm{TESS}-\rm{matched}~\rm{Events}$")
ax_joint.scatter(para2[:t2,0],para2[:t2,1],marker='*',c=cl,s=15)##,label=r"$\rm{Detectable}~\rm{Events}$")

ax_marg_x.hist(para1[:t1,0],25,density=False,histtype='bar',ec='gray',facecolor='gray',alpha=0.8,rwidth=1.0)
ax_marg_x.hist(para2[:t2,0],25,density=False,histtype='bar',ec='m',facecolor='m', alpha=0.8,rwidth=1.0)
y_vals=ax_marg_x.get_yticks()
ax_marg_x.set_yticklabels(['{:.2f}'.format(float(1.0*x*(1.0/t1))) for x in y_vals]) 
ax2=ax_marg_x.twinx()
ax2.step(   arx,eff[:,1],where='pre',lw=1.5,linestyle='-',color="k")
ax2.scatter(arx,eff[:,1],marker="o",facecolors='k',edgecolors='gray',s=26.0)
ax2.set_xlim(-1.7,1.4)
plt.setp(ax2.get_yticklabels(), visible=False)



ax_marg_y.hist(para1[:t1,1],25, density=False, histtype='bar',ec='gray',facecolor='gray',alpha=0.8,rwidth=1.0, orientation="horizontal")
ax_marg_y.hist(para2[:t2,1],25,density=False,histtype='bar',ec='m',facecolor='m', alpha=0.8,rwidth=1.0,orientation="horizontal")
y_vals=ax_marg_y.get_xticks()
ax_marg_y.set_xticklabels(['{:.2f}'.format(float(1.0*x*(1.0/t1))) for x in y_vals]) 
ax3=ax_marg_y.twiny()
ax3.step(   eff[:,3],ary,where='pre',lw=1.5,linestyle='-',color="k")
ax3.scatter(eff[:,3],ary,marker="o",facecolors='k',edgecolors='gray',s=26.0)
ax3.set_ylim(1.0,27.4)
plt.setp(ax3.get_xticklabels(), visible=False)

plt.setp(ax_marg_x.get_xticklabels(), visible=False)
plt.setp(ax_marg_y.get_yticklabels(), visible=False)
ax_joint.set_xlabel(r"$\log_{10}[u_{0}/\rho_{\star}]$",fontsize=20)
ax_joint.set_ylabel(r"$T(\rm{days})$",fontsize=20)
ax_joint.set_xlim(-1.7,1.4)
ax_joint.set_ylim(1.0,27.4)
fig=plt.gcf()
fig.tight_layout(pad=0.1)
fig.savefig("./HistoTESS/AMaps2a.jpg", dpi=200)






#####################################################################################################################
#######################################log(Rho*) Vs Log(RhoL) #######################################################
#####################################################################################################################
arx=np.array([-0.6, -0.45, -0.2,  0.0,  0.2,  0.4, 0.55, 0.7])##log10(rhos)
ary=np.array([-3.2, -3.1, -3.0, -2.9, -2.7, -2.6, -2.5, -2.4])##log10(rhol)
eff=np.zeros((len(arx),4))
cl=[]
para1=np.zeros((j*2,2)); 
para2=np.zeros((k*2,2)); 
t1=0; t2=0; 
for i in range(j):
    if(pars[i,34]>0 and pars[i,36]>0):     
        para1[t1,:]=np.array([pars[i,34],pars[i,36]]); t1+=1
        if(pars[i,48]>0): 
            para2[t2,:]=np.array([pars[i,34],pars[i,36]]); cl.append(col[int(pars[i,46])]); t2+=1
          

para1[:t1,:]=np.log10(para1[:t1,:])
para2[:t2,:]=np.log10(para2[:t2,:])            
for i in range(t1):
    i1=findin(para1[i,0],arx); eff[i1,0]+=1.0    
    i2=findin(para1[i,1],ary); eff[i2,2]+=1.0   
for i in range(t2):
    i1=findin(para2[i,0],arx); eff[i1,1]+=1.0    
    i2=findin(para2[i,1],ary); eff[i2,3]+=1.0       
eff[:,1]=eff[:,1]/(eff[:,0]+0.0000004361756)#log(rho*) 
eff[:,3]=eff[:,3]/(eff[:,2]+0.0000004361756)#log(rhoL)          



fig = plt.figure(figsize=(8,6))
gs = GridSpec(4,4)
ax_joint = fig.add_subplot(gs[1:4,0:3])
ax_marg_x = fig.add_subplot(gs[0,0:3])
ax_marg_y = fig.add_subplot(gs[1:4,3])
ax_joint.scatter(para1[:t1,0],para1[:t1,1],marker='o',c='k',s=13.5)##,label=r"$\rm{TESS}-\rm{matched}~\rm{Events}$")
ax_joint.scatter(para2[:t2,0],para2[:t2,1],marker='*',c=cl,s=15)##,label=r"$\rm{Detectable}~\rm{Events}$")
#ax_joint.scatter(para2[0,0], para2[0, 1],marker='*',c=co[0],s=14.5,label=r"$\rm{Detectable}~\rm{by}~\rm{Eclipse}$")
#ax_joint.scatter(para2[10,0],para2[10,1],marker='*',c=co[10],s=14.5,label=r"$\rm{Detectable}~\rm{by}~\rm{Lensing}$")

ax_marg_x.hist(para1[:t1,0],25,density=False,histtype='bar',ec='gray',facecolor='gray', alpha=0.8,rwidth=1.0)
ax_marg_x.hist(para2[:t2,0],25,density=False,histtype='bar',ec='m',facecolor='m', alpha=0.8,rwidth=1.0)
y_vals=ax_marg_x.get_yticks()
ax_marg_x.set_yticklabels(['{:.2f}'.format(float(1.0*x*(1.0/t1))) for x in y_vals]) 
ax2=ax_marg_x.twinx()
ax2.step(   arx,eff[:,1],where='pre',lw=1.5,linestyle='-',color="k")
ax2.scatter(arx,eff[:,1],marker="o",facecolors='k',edgecolors='gray',s=26.0)
ax2.set_xlim(-0.59, 0.5)
plt.setp(ax2.get_yticklabels(), visible=False)



ax_marg_y.hist(para1[:t1,1],25,density=False,histtype='bar',ec='gray',facecolor='gray',alpha=0.8,rwidth=1,orientation="horizontal")
ax_marg_y.hist(para2[:t2,1],25,density=False,histtype='bar',ec='m',facecolor='m',alpha=0.8,rwidth=1,orientation="horizontal")
y_vals=ax_marg_y.get_xticks()
ax_marg_y.set_xticklabels(['{:.2f}'.format(float(1.0*x*(1.0/t1))) for x in y_vals]) 
ax3=ax_marg_y.twiny()
ax3.step(   eff[:,3],ary,where='pre',lw=1.5,linestyle='-',color="k")
ax3.scatter(eff[:,3],ary,marker="o",facecolors='k',edgecolors='gray',s=26.0)
ax3.set_ylim(-3.25, -2.4)
plt.setp(ax3.get_xticklabels(), visible=False)


plt.setp(ax_marg_x.get_xticklabels(), visible=False)
plt.setp(ax_marg_y.get_yticklabels(), visible=False)
ax_joint.set_xlabel(r"$\log_{10}[\rho_{\star}]$",fontsize=20)
ax_joint.set_ylabel(r"$\log_{10}[\rho_{\rm{l}}]$",fontsize=20)
ax_joint.set_xlim(-0.6, 0.5)
ax_joint.set_ylim(-3.25, -2.4)
#legend=ax_joint.legend(prop={"size":15},loc='best',fancybox=True, shadow=True,framealpha=0.95)
#legend.get_frame().set_facecolor('white')
fig=plt.gcf()
fig.tight_layout(pad=0.1)
fig.savefig("./HistoTESS/AMaps3a.jpg", dpi=200)





#####################################################################################################################
#######################################Log(Rhos) VS Ratio ###########################################################
#####################################################################################################################
arx=np.array([-0.6, -0.45, -0.2,  0.0,  0.2,  0.4, 0.6, 0.62])##log10(rhos)
ary=np.array([-6.3, -5.7, -5.0,-4.5,-3.7,-3.1, -2.5,-1.6])##log10(Flux_ratio)
eff=np.zeros((len(arx),4))
cl=[]
para1=np.zeros((j*2,2)); 
para2=np.zeros((k*2,2)); 
t1=0; t2=0; 
for i in range(j):
    if(pars[i,34]>0):     
        para1[t1,:]=np.array([pars[i,34],pars[i,28]]); t1+=1
        if(pars[i,48]>0): 
            para2[t2,:]=np.array([pars[i,34],pars[i,28]]); cl.append(col[int(pars[i,46])]); t2+=1
    
    
           
para1[:t1,:]=np.log10(para1[:t1,:])
para2[:t2,:]=np.log10(para2[:t2,:])            
for i in range(t1):
    i1=findin(para1[i,0],arx); eff[i1,0]+=1.0    
    i2=findin(para1[i,1],ary); eff[i2,2]+=1.0   
for i in range(t2):
    i1=findin(para2[i,0],arx); eff[i1,1]+=1.0    
    i2=findin(para2[i,1],ary); eff[i2,3]+=1.0       
eff[:,1]=eff[:,1]/(eff[:,0]+0.0000004361756)#u0/rhos   
eff[:,3]=eff[:,3]/(eff[:,2]+0.0000004361756)#period             


fig = plt.figure(figsize=(8,6))
gs = GridSpec(4,4)
ax_joint = fig.add_subplot(gs[1:4,0:3])
ax_marg_x = fig.add_subplot(gs[0,0:3])
ax_marg_y = fig.add_subplot(gs[1:4,3])
ax_joint.scatter(para1[:t1,0],para1[:t1,1],marker='o',c='k',s=13.5,label=r"$\rm{Simulated}~\rm{Events}$")
ax_joint.scatter(para2[:t2,0],para2[:t2,1],marker='*',c=cl,s=15,label=r"$\rm{Detectable}~\rm{Events}$")


ax_marg_x.hist(para1[:t1,0],25,density=False,histtype='bar',ec='gray',facecolor='gray', alpha=0.8,rwidth=1.0)
ax_marg_x.hist(para2[:t2,0],25,density=False,histtype='bar',ec='m',facecolor='m', alpha=0.8,rwidth=1.0)
y_vals=ax_marg_x.get_yticks()
ax_marg_x.set_yticklabels(['{:.2f}'.format(float(1.0*x*(1.0/t1))) for x in y_vals]) 
ax2=ax_marg_x.twinx()
ax2.step(   arx,eff[:,1],where='pre',lw=1.5,linestyle='-',color="k")
ax2.scatter(arx,eff[:,1],marker="o",facecolors='k',edgecolors='gray',s=26.0)
ax2.set_xlim(-0.59, 0.62)
plt.setp(ax2.get_yticklabels(), visible=False)

ax_marg_y.hist(para1[:t1,1],25, density=False,histtype='bar',ec='gray',facecolor='gray', alpha=0.8,rwidth=1.0, orientation="horizontal")
ax_marg_y.hist(para2[:t2,1],25,density=False,histtype='bar',ec='m',facecolor='m', alpha=0.8,rwidth=1.0,orientation="horizontal")
y_vals=ax_marg_y.get_xticks()
ax_marg_y.set_xticklabels(['{:.2f}'.format(float(1.0*x*(1.0/t1))) for x in y_vals]) 
ax3=ax_marg_y.twiny()
ax3.step(   eff[:,3],ary,where='pre',lw=1.5,linestyle='-',color="k")
ax3.scatter(eff[:,3],ary,marker="o",facecolors='k',edgecolors='gray',s=26.0)
ax3.set_ylim(-6.5, -1.45)
plt.setp(ax3.get_xticklabels(), visible=False)


plt.setp(ax_marg_x.get_xticklabels(), visible=False)
plt.setp(ax_marg_y.get_yticklabels(), visible=False)
ax_joint.set_xlabel(r"$\log_{10}[\rho_{\star}]$",fontsize=20)
ax_joint.set_ylabel(r"$\log_{10}[\mathcal{F}]$",fontsize=20)
ax_joint.set_xlim(-0.6, 0.62)
ax_joint.set_ylim(-6.5, -1.45)
#legend=ax_joint.legend(prop={"size":16}, loc='best' ,fancybox=True, shadow=True,framealpha=0.8)
#legend.get_frame().set_facecolor('white')
fig=plt.gcf()
fig.tight_layout(pad=0.1)
fig.savefig("./HistoTESS/AMaps4a.jpg", dpi=200)





#####################################################################################################################
#######################################Log(Delta t) VS Ratio ########################################################
#####################################################################################################################
arx=np.array([-1.0, -0.7, -0.4, -0.1, 0.2, 0.5, 0.75, 1.0])##log10(duration (minute))
ary=np.array([-6.5, -5.7, -5.0,-4.5,-3.7,-3.1, -2.5,-1.9])##log10(Flux_ratio)
eff=np.zeros((len(arx),4))
cl=[]
para1=np.zeros((j*2,2)); 
para2=np.zeros((k*2,2)); 
t1=0; t2=0; 
for i in range(j):
    if(pars[i,42]>0):     
        para1[t1,:]=np.array([pars[i,42]*cadence*24*60.0 ,pars[i,28]]); t1+=1
        if(pars[i,48]>0): 
            para2[t2,:]=np.array([pars[i,42]*cadence*24.0*60.0,pars[i,28]]); cl.append(col[int(pars[i,46])]); t2+=1
    
    
           
para1[:t1,:]=np.log10(para1[:t1,:])
para2[:t2,:]=np.log10(para2[:t2,:])            
for i in range(t1):
    i1=findin(para1[i,0],arx); eff[i1,0]+=1.0    
    i2=findin(para1[i,1],ary); eff[i2,2]+=1.0   
for i in range(t2):
    i1=findin(para2[i,0],arx); eff[i1,1]+=1.0    
    i2=findin(para2[i,1],ary); eff[i2,3]+=1.0       
eff[:,1]=eff[:,1]/(eff[:,0]+0.0000004361756)#u0/rhos   
eff[:,3]=eff[:,3]/(eff[:,2]+0.0000004361756)#period             


fig = plt.figure(figsize=(8,6))
gs = GridSpec(4,4)
ax_joint = fig.add_subplot(gs[1:4,0:3])
ax_marg_x = fig.add_subplot(gs[0,0:3])
ax_marg_y = fig.add_subplot(gs[1:4,3])
ax_joint.scatter(para1[:t1,0],para1[:t1,1],marker='o',c='k',s=13.5,label=r"$\rm{Simulated}~\rm{Events}$")
ax_joint.scatter(para2[:t2,0],para2[:t2,1],marker='*',c=cl,s=15,label=r"$\rm{Detectable}~\rm{Events}$")


ax_marg_x.hist(para1[:t1,0],25,density=False,histtype='bar',ec='gray',facecolor='gray', alpha=0.8,rwidth=1.0)
ax_marg_x.hist(para2[:t2,0],25,density=False,histtype='bar',ec='m',facecolor='m', alpha=0.8,rwidth=1.0)
y_vals=ax_marg_x.get_yticks()
ax_marg_x.set_yticklabels(['{:.2f}'.format(float(1.0*x*(1.0/t1))) for x in y_vals]) 
ax2=ax_marg_x.twinx()
ax2.step(   arx,eff[:,1],where='pre',lw=1.5,linestyle='-',color="k")
ax2.scatter(arx,eff[:,1],marker="o",facecolors='k',edgecolors='gray',s=26.0)
ax2.set_xlim(-1.0, 1.0)
plt.setp(ax2.get_yticklabels(), visible=False)



ax_marg_y.hist(para1[:t1,1],25, density=False,histtype='bar',ec='gray',facecolor='gray', alpha=0.8,rwidth=1.0, orientation="horizontal")
ax_marg_y.hist(para2[:t2,1],25,density=False,histtype='bar',ec='m',facecolor='m', alpha=0.8,rwidth=1.0,orientation="horizontal")
y_vals=ax_marg_y.get_xticks()
ax_marg_y.set_xticklabels(['{:.2f}'.format(float(1.0*x*(1.0/t1))) for x in y_vals]) 
ax3=ax_marg_y.twiny()
ax3.step(   eff[:,3],ary,where='pre',lw=1.5,linestyle='-',color="k")
ax3.scatter(eff[:,3],ary,marker="o",facecolors='k',edgecolors='gray',s=26.0)
ax3.set_ylim(-6.5, -1.5)
plt.setp(ax3.get_xticklabels(), visible=False)


plt.setp(ax_marg_x.get_xticklabels(), visible=False)
plt.setp(ax_marg_y.get_yticklabels(), visible=False)
ax_joint.set_xlabel(r"$\log_{10}[\rho_{\star}]$",fontsize=20)
ax_joint.set_ylabel(r"$\log_{10}[\mathcal{F}]$",fontsize=20)
ax_joint.set_xlim(-1.0,  1.0)
ax_joint.set_ylim(-6.5, -1.5)
#legend=ax_joint.legend(prop={"size":16}, loc='best' ,fancybox=True, shadow=True,framealpha=0.8)
#legend.get_frame().set_facecolor('white')
fig=plt.gcf()
fig.tight_layout(pad=0.1)
fig.savefig("./HistoTESS/AMaps5a.jpg", dpi=200)





#####################################################################################################################
#######################################MASS_N Vs Incination #########################################################
#####################################################################################################################
arx=np.array([0.5, 0.7,0.9, 1.1, 1.3, 1.5, 1.7,1.9])##Mass_NS_lens
ary=np.array([0.0, 0.05, 0.1, 0.5, 1.0, 3.0, 5.0,  8.0])##Inclination angle degree
eff=np.zeros((len(arx),4))
for i in range(j):
    i1=findin(pars[i,16],arx);  eff[i1,0]+=1.0      
    i2=findin(pars[i,22],ary);  eff[i2,2]+=1.0
    if(pars[i,48]>0 or pars[i,49]>0):
        eff[i1,1]+=1.0
        eff[i2,3]+=1.0         
eff[:,1]=eff[:,1]/(eff[:,0]+1.0e-7)#Lens_mass   
eff[:,3]=eff[:,3]/(eff[:,2]+1.0e-7)#source_mass             



fig = plt.figure(figsize=(8,6))
gs = GridSpec(4,4)
ax_joint = fig.add_subplot( gs[1:4,0:3])
ax_marg_x = fig.add_subplot(gs[0,0:3])
ax_marg_y = fig.add_subplot(gs[1:4,3])
ax_joint.scatter(pars[:j,16],pars[:j,22],marker='o',c='k',s=13.5,label=r"$\rm{Simulated}~\rm{Events}$")
ax_joint.scatter(pard[:k,16],pard[:k,22],marker='*',c=co[:k],s=15,label=r"$\rm{Detectable}~\rm{Events}$")

ax_marg_x.hist(pars[:j,16],25,density=False,histtype='bar',ec='gray',facecolor='gray', alpha=0.8,rwidth=1.0)
ax_marg_x.hist(pard[:k,16],25,density=False,histtype='bar',ec='m',facecolor='m', alpha=0.8,rwidth=1.0)
y_vals=ax_marg_x.get_yticks()
ax_marg_x.set_yticklabels(['{:.2f}'.format(float(1.0*x*(1.0/j))) for x in y_vals]) 
ax2=ax_marg_x.twinx()
ax2.step(   arx,eff[:,1],where='pre',lw=1.5,linestyle='-',color="k")
ax2.scatter(arx,eff[:,1],marker="o",facecolors='k',edgecolors='gray',s=26.0)
ax2.set_xlim(0.45, 2.22)
plt.setp(ax2.get_yticklabels(), visible=False)


ax_marg_y.hist(pars[:j,22],25,density=False,histtype='bar',ec='gray',facecolor='gray',alpha=0.8,rwidth=1,orientation="horizontal")
ax_marg_y.hist(pard[:k,22],25,density=False,histtype='bar',ec='m',facecolor='m',alpha=0.8,rwidth=1.0,orientation="horizontal")
y_vals=ax_marg_y.get_xticks()
ax_marg_y.set_xticklabels(['{:.2f}'.format(float(1.0*x*(1.0/j))) for x in y_vals]) 
ax3=ax_marg_y.twiny()
ax3.step(   eff[:,3],ary,where='pre',lw=1.5,linestyle='-',color="k")
ax3.scatter(eff[:,3],ary,marker="o",facecolors='k',edgecolors='k',s=26.0)
ax3.set_ylim(0.0,6.0)
plt.setp(ax3.get_xticklabels(), visible=False)


plt.setp(ax_marg_x.get_xticklabels(), visible=False)
plt.setp(ax_marg_y.get_yticklabels(), visible=False)
ax_joint.set_xlabel(r"$M_{\rm{NS}}(M_{\odot})$",fontsize=20)
ax_joint.set_ylabel(r"$\rm{Inclination}(\rm{degree})$",fontsize=20)
ax_joint.set_xlim(0.45, 2.22)
ax_joint.set_ylim(0.0,6.0)
legend=ax_joint.legend(prop={"size":15}, loc='best' ,fancybox=True, shadow=True,framealpha=0.45)
legend.get_frame().set_facecolor('white')

fig=plt.gcf()
fig.tight_layout(pad=0.1)
fig.savefig("./HistoTESS/AMaps6a.jpg", dpi=200)
print ("One plot ***************************************")



#####################################################################################################################
#######################################Histograms    ################################################################
#####################################################################################################################
nam0=["count", "Flags", "Latitude", "Longitude","nums", "Dist1", "s.mass", "s.Rstar", "s.Lumi", "s.Teff", "s.Logg",   "s.limb", "s.Map", "s.Mab", "s.ext","cdpp", "l.MBH", "l.RBH","l.Teff" , "l.age" ,"RocheLobe","l.Lumi", "l.inc", "l.tet", "l.ecen", "l.period", "log10(l.a/(s.Rstar*Rsun))", "l.tp", "l.ratio", "Baseline", "l1", "l2", "o1", "o2", "ros[0]", "ros[1]", "rol[0]", "rol[1]", "imp[0]", "imp[1]", "depN[0]", "depN[1]", r"$\log_{10}[\Delta t(\rm{minute})]$","dur[1](min)", "snr[0]", "snr[1]", "kin[0]", "kin[1]", "flagd[0]", "flagd[1]", "ea", "deltaA0","emt0", "ntran"]#54
pars[:j,42]=np.log10(pars[:j,42]*cadence*24.0*60.0+1e-8)#duration(minute)
pars[:j,43]=np.log10(pars[:j,43]*cadence*24.0*60.0+1e-8)#duration(minute) 
pard[:k,42]=np.log10(pard[:k,42]*cadence*24.0*60.0+1e-8)#duration
pard[:k,43]=np.log10(pard[:k,43]*cadence*24.0*60.0+1e-8) 
for i in range(nc):
    plt.clf()
    fig= plt.figure(figsize=(8,6))
    ax= plt.gca()              
    plt.hist(pars[:j,i],30,histtype='bar',ec='darkgreen',facecolor='green',alpha=0.6, rwidth=1.5)
    plt.hist(pard[:k,i],30,histtype='bar',ec='darkred',facecolor='red',alpha=0.4, rwidth=1.5)
    y_vals = ax.get_yticks()
    ax.set_yticks(y_vals)
    ax.set_yticklabels(['{:.2f}'.format(float(1.0*x*(1.0/j))) for x in y_vals]) 
    y_vals = ax.get_yticks()
    plt.ylim([np.min(y_vals), np.max(y_vals)])
    ax.set_ylabel(r"$\rm{Normalized}~\rm{Distribution}$",fontsize=19,labelpad=0.1)
    ax.set_xlabel(str(nam0[i]),fontsize=19,labelpad=0.1)
    plt.xticks(fontsize=17, rotation=0)
    plt.yticks(fontsize=17, rotation=0)
    if(i==42):  plt.xlim(-1.0, 2.0)
    plt.grid("True")
    plt.grid(linestyle='dashed')
    fig=plt.gcf()
    fig.savefig("./HistoTESS/hsimC{0:d}.jpg".format(i),dpi=200)


###############################################################################
dura=np.zeros((j,2))
nz0=0; nz1=0
for i in range(j):  
    if(pars[i,42]>0.0):     
        dura[nz0,0]=np.log10(pars[i,42]*cadence*24.0*60.0); nz0+=1 
        if(i<k and pard[i,42]>0.0): 
            dura[nz1,1]=np.log10(pard[i,42]*cadence*24.0*60.0);  nz1+=1
    
plt.clf()
plt.cla()
fig= plt.figure(figsize=(8,6))
ax= plt.gca()              
plt.hist(dura[:nz0,0],20,histtype='bar',ec='k',facecolor='gray',alpha=0.8, rwidth=1.5)
plt.hist(dura[:nz1,1],20,histtype='bar',ec='darkred',facecolor='magenta',alpha=0.6, rwidth=1.5)
y_vals = ax.get_yticks()
ax.set_yticks(y_vals)
ax.set_yticklabels(['{:.1f}'.format(float(100.0*x*(1.0/nz0))) for x in y_vals]) 
y_vals = ax.get_yticks()
plt.ylim([np.min(y_vals), np.max(y_vals)])
ax.set_ylabel(r"$\rm{Normalized}~\rm{distribution}[\%]$",fontsize=19,labelpad=0.1)
ax.set_xlabel(r"$\log_{10}[\Delta t(\rm{minutes})]$",fontsize=19,labelpad=0.1)
plt.xticks(fontsize=17, rotation=0)
plt.yticks(fontsize=17, rotation=0)
plt.xlim(-1,1)
plt.grid("True")
plt.grid(linestyle='dashed')
fig=plt.gcf()
fig.savefig("./HistoTESS/Duration.jpg" ,dpi=200)


#####################################################################################################################
#######################################Scatter plots ################################################################
#####################################################################################################################


plt.clf()
plt.cla()
fig= plt.figure(figsize=(8,6))
ax= plt.gca()     
plt.scatter(pars[:j,16],np.log10(pars[:j,28]),marker='o',c='k',s=13.5,label=r"$\rm{Simulated}~\rm{Events}$")
plt.scatter(pard[:k,16],np.log10(pard[:k,28]),marker='*',c='b',s=15,label=r"$\rm{Detectable}~\rm{Events}$")
ax.set_ylabel(r"$\log_{10}[\mathcal{F}]$",fontsize=19,labelpad=0.1)
ax.set_xlabel(r"$\rm{Mass}_{\rm{NS}}(M_{\odot})$",fontsize=19,labelpad=0.1)
plt.xticks(fontsize=17, rotation=0)
plt.yticks(fontsize=17, rotation=0)
plt.xlim(1.2, 2.4)
plt.ylim(-6, -1)
plt.grid("True")
plt.grid(linestyle='dashed')
fig=plt.gcf()
fig.savefig("./HistoTESS/MassRatio.jpg" ,dpi=200)

################################################################################    
    
plt.clf()
plt.cla()
fig= plt.figure(figsize=(8,6))
ax= plt.gca()     
plt.scatter(pars[:j,6],np.log10(pars[:j,28]),marker='o',c='k',s=13.5,label=r"$\rm{Simulated}~\rm{Events}$")
plt.scatter(pard[:k,6],np.log10(pard[:k,28]),marker='*',c=cl,s=15,label=r"$\rm{Detectable}~\rm{Events}$")
ax.set_ylabel(r"$\log_{10}[L_{\rm{WD}}/L_{\rm{NS}}]$",fontsize=19,labelpad=0.1)
ax.set_xlabel(r"$\rm{Mass}_{\rm{WD}}(M_{\odot})$",fontsize=19,labelpad=0.1)
plt.xticks(fontsize=17, rotation=0)
plt.yticks(fontsize=17, rotation=0)
#plt.xlim(1.2, 2.4)
#plt.ylim(-6, -1)
plt.grid("True")
plt.grid(linestyle='dashed')
fig=plt.gcf()
fig.savefig("./HistoTESS/MassRatio2.jpg" ,dpi=200)


plt.clf()
plt.cla()
fig= plt.figure(figsize=(8,6))
ax= plt.gca()     
plt.scatter(pars[:j,6],pars[:j,9],marker='o',c='k',s=13.5,label=r"$\rm{Simulated}~\rm{Events}$")
plt.scatter(pard[:k,6],pard[:k,9],marker='*',c=cl,s=15,label=r"$\rm{Detectable}~\rm{Events}$")
ax.set_ylabel(r"$T_{\rm{WD}}(K)$",fontsize=19,labelpad=0.1)
ax.set_xlabel(r"$\rm{Mass}_{\rm{WD}}(M_{\odot})$",fontsize=19,labelpad=0.1)
plt.xticks(fontsize=17, rotation=0)
plt.yticks(fontsize=17, rotation=0)
#plt.xlim(1.2, 2.4)
#plt.ylim(-6, -1)
plt.grid("True")
plt.grid(linestyle='dashed')
fig=plt.gcf()
fig.savefig("./HistoTESS/MassTemWD.jpg" ,dpi=200)

    

#####################################################################################################################
#######################################Efficiency plot###############################################################
#####################################################################################################################
nam=[r"$\rm{Inclination}(\rm{deg})$",r"$\rm{T}(\rm{days})$",r"$\log_{10}[\mathcal{F}]$",r"$M_{\rm{WD}}(M_{\odot})$", 
r"$M_{\rm{NS}}(M_{\odot})$",r"$\log_{10}[\rho_{\star}]$",r"$\log_{10}[u_{0}/\rho_{\star}]$", r"$\Delta t(\rm{min})$"]
ng=10# number of grids
nx=8## number of parameters
xar=np.zeros([nx, ng, 3])
xar[0,:,0]= np.array([0.0,0.2, 0.5, 1.0, 1.5,  2.0,  2.5,  3.0, 5.0,  7.0])## inclination
xar[1,:,0]= np.array([1.0,2.0, 4.0, 6.0, 8.0,  10.0,13.0, 15.0,20.0, 25.0])## Orbital period
xar[2,:,0]= np.array([-6,-5.5, -5, -4.5, -4,  -3.5,  -3., -2.5,-2.0, -1.5])## log10(Flaux_ratio)
xar[3,:,0]= np.array([0.17,0.31,0.44,0.58,0.72, 0.85,1.0, 1.12, 1.26, 1.39 ])##Mass_WD
xar[4,:,0]= np.array([1.2,1.3,1.47,1.6,1.73,1.87, 2.0, 2.13, 2.27, 2.39 ])##MAss_NS
xar[5,:,0]= np.array([-0.5, -0.4, -0.3, -0.2, -0.1, 0.0, 0.1, 0.2, 0.3, 0.5])## log10(rho*)
xar[6,:,0]= np.array([-1.0, -0.7, -0.4, -0.1, 0.2, 0.5, 0.8, 1.1, 1.4, 1.7])## log10(u0/rho*)
xar[7,:,0]= np.array([0.0, 1.5, 3.0, 4.5, 6.0, 7.5, 9.0,10.5, 12.0, 13.5]) ## duration(min)


for i in range(j):
    flag=0.0;
    if(pars[i,48]>0 or pars[i,49]>0): flag=1.0
    i1=findin(         pars[i,22], xar[0,:,0]); xar[0,i1,1]+=1.0;  xar[0,i1,2]+= 1.0*flag# inclinatin 
    i1=findin(         pars[i,25], xar[1,:,0]); xar[1,i1,1]+=1.0;  xar[1,i1,2]+= 1.0*flag# period 
    i1=findin(np.log10(pars[i,28]),xar[2,:,0]); xar[2,i1,1]+=1.0;  xar[2,i1,2]+= 1.0*flag# log10(ratio) 
    i1=findin(         pars[i,6],  xar[3,:,0]); xar[3,i1,1]+=1.0;  xar[3,i1,2]+= 1.0*flag#Mass_wd  
    i1=findin(         pars[i,16], xar[4,:,0]); xar[4,i1,1]+=1.0;  xar[4,i1,2]+= 1.0*flag#Mass_ns  
    i1=findin(np.log10(pars[i,34]),xar[5,:,0]); xar[5,i1,1]+=1.0;  xar[5,i1,2]+= 1.0*flag#log10(rho*)  
    i1=findin(np.log10(pars[i,38]),xar[6,:,0]); xar[6,i1,1]+=1.0;  xar[6,i1,2]+= 1.0*flag#log10(u0/rho*)  
    i1=findin(         pars[i,42], xar[7,:,0]); xar[7,i1,1]+=1.0;  xar[7,i1,2]+= 1.0*flag##duration(min)      
    
    
    
epsi=0.000000018570675
for i in range (nx) : 
    xar[i,:,2]=xar[i,:,2]*100.0/(xar[i,:,1]+epsi)       

    plt.clf()
    plt.cla()
    plt.figure(figsize=(8,6))
    fig, ax = plt.subplots()
    plt.step(xar[i,:,0],xar[i,:,2],where='pre',lw=2.1,linestyle='-',color="gray",label=r"$WD+NS$")
    plt.scatter(xar[i,:,0],xar[i,:,2],marker="o",facecolors='k',        edgecolors='gray',s=36.0)
    plt.xlim([ xar[i,0,0] , xar[i,ng-1,0] ])
    plt.ylabel(r"$\varepsilon[\%]$",fontsize=21,labelpad=0)
    plt.xlabel(str(nam[i]),fontsize=22,labelpad=0.1)
    plt.xticks(fontsize=20, rotation=0)
    plt.yticks(fontsize=20, rotation=0)
    ax.yaxis.set_major_formatter(FormatStrFormatter('%.1f'))
    plt.grid("True")
    plt.grid(linestyle='dashed')
    if(i==0): 
        plt.legend()
        plt.legend(loc='best',fancybox=True, shadow=True)
        plt.legend(prop={"size":21})
    fig.tight_layout()    
    fig=plt.gcf()
    fig.savefig("./HistoTESS/EffiW{0:d}.jpg".format(i),dpi=200)





