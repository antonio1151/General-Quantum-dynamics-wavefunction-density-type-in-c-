#include <iostream>
#include <vector>
#include <complex>
#include <functional>
using namespace std;

class QD{
    double m_t,m_timestep,m_tout;
    int m_numsteps;
    int m_indx=0; //flag to determine if the dynamics is performed using wavefuntion (1) or density (2)
    double m_hbar=0.6582; //Reduced Planck constant in eV*fs
    vector <vector<complex <double>>> m_rho0; // density matrix at t=0
    vector<complex <double>> m_wf0; //wavefunction at t=0
    function <vector <vector<complex <double>>>(double,vector <complex <double>>)>Hamiltonian;
    struct DM
    {
        vector< vector <vector <complex <double>>>>results;
    };
    struct WF{
        vector <vector <complex <double>>> results;
    };
    

public:
//Result variables
    DM dynamics_DM;
    WF dynamics_WF;

    QD(int numstep,double init_time,double time_step,double tout,vector<complex <double>> wf0,int indx)
    : m_t(init_time),m_numsteps(numstep),m_timestep(time_step),m_tout(tout),
    m_wf0(wf0), /// initial wavefunction
    m_indx(indx)//flag for wavefuntion (1) or density (2) quantum dynamics
    {
        if(m_indx==0){
            cout<<"ERROR, You must declare the type of dyanmics. 1 for wavefucntion and 2 for density"<<endl;
            exit(-1);
        }
        if(m_indx!=1){
            cout<<"ERROR, the flag is wrong"<<endl;
            exit(-1);
        } 
    }

    QD(int numstep,double init_time,double time_step,double tout,vector <vector<complex <double>>> rho0,int indx)
    : m_t(init_time),m_numsteps(numstep),m_timestep(time_step),m_tout(tout),
    m_rho0(rho0), /// initial density matrix
    m_indx(indx)//flag for wavefuntion (1) or density (2) quantum dynamics
    {
        if(m_indx==0){
            cout<<"ERROR, You must declare the type of dyanmics. 1 for wavefucntion and 2 for density"<<endl;
            exit(-1);
        }  
        if(m_indx!=2){
            cout<<"ERROR, the flag is wrong"<<endl;
            exit(-1);
        } 
    }


    void set_Hamiltonian(function <vector <vector<complex <double>>>(double,vector <complex <double>>)>Hamil){
        Hamiltonian=Hamil;
    }
    
    vector<vector<complex <double>>> execute_Hamiltonina(double arg1,vector <complex <double>> arg2) {
        if (Hamiltonian) {  // Check if the function is set
            return Hamiltonian(arg1, arg2);
        } else {
            cout << "Error: Hamiltonian function is not set!" << endl;
            exit(-1);
        }
    }


    void evolution(vector <complex <double>> arg){
        if (m_indx==1){
            dynamics_WF.results=wf_evolution(m_wf0,arg);
        }
        else if (m_indx==2){
            dynamics_DM.results=density_evolution(m_rho0,arg);
        }
    }
    vector <vector <complex <double>>> wf_evolution(vector <complex <double>>wf0,vector <complex <double>>arg){
        vector <vector <complex <double>>> wf_times;
        wf_times=evolution_wf(wf0,arg);
        return wf_times;
    }

    vector< vector <vector <complex <double>>>> density_evolution(vector <vector <complex <double>>>rho0,vector <complex <double>>arg){
        vector< vector <vector <complex <double>>>> DM_times;
        DM_times=evolution_dm(rho0,arg);
        return DM_times;
    }
    private:
///Matrix multiplication
vector <vector<complex <double>>> matmul(vector <vector<complex <double>>> &a,vector <vector<complex <double>>> &b){
    int m=a.size();
    int n=a[0].size();
    int l=b.size();
    int p=b[0].size();
    vector <vector<complex <double>>> c(m,vector<complex <double>>(p,0.0));
    if (l!=n){
        cout<<"ERROR, The matrices do not have the right dimension"<<endl;
    }
    for (int i=0;i<m;i++){
        for (int j=0;j<p;j++){
            for (int ii=0;ii<n;ii++){
                c[i][j]+=a[i][ii]*b[ii][j];
            }
        }
    }
    return c;
}
////Equation of motion
/////wavefunction: time independent schrodinger equation in (eV and fs)
    vector <complex<double>> EOM_wf(double time, vector <complex <double>>wf0,vector <complex <double>>arg){
        vector <vector<complex<double>>> Hamil=execute_Hamiltonina(time,arg);
        int n=wf0.size();
        vector <complex <double>>wf_t(n,0.0);
        for (int i=0;i<n;i++){
            for (int j=0;j<n;j++){
                wf_t[i]+=Hamil[i][j]*wf0[j];
            }
            wf_t[i]=-1.0i*wf_t[i]/m_hbar;
        }
        return wf_t;
    } 
/////Density matrix: Liouville–von Neumann equation
/*
ihbar dRho/dt = H*Rho-Rho*H
Rho can be any operator in Heisenberg picture
*/
vector <vector <complex <double>>> EOM_DM(double time, vector <vector <complex <double>>> rho0,vector <complex <double>>arg){
    vector <vector<complex<double>>> Hamil=execute_Hamiltonina(time,arg);
    int n=Hamil.size();
    vector <vector<complex<double>>> HRho,RhoH;
    HRho=matmul(Hamil,rho0);
    RhoH=matmul(rho0,Hamil);
    for (int i=0;i<n;i++){
        for (int j=0;j<n;j++){
            rho0[i][j]=-1.0i*(HRho[i][j]-RhoH[i][j])/m_hbar;
        }
    }
    return rho0;

}

// intergration method
//   wavefunction 
    vector <complex <double>> rk4_wavefunction(double time,vector <complex <double>> wf, vector <complex <double>> arg){
        vector <complex <double>> k1,k2,k3,wf_f;
        vector <complex <double>> temp_i,temp_f;
        complex <double> tempc;
        int dimension=wf.size();

        //k1
        temp_i=EOM_wf(time,wf,arg);
        for (int i=0;i<dimension;i++){
            k1.push_back(m_timestep*temp_i[i]);
            temp_f.push_back(wf[i]+k1[i]/2.0);
        }

        //k2
        temp_i=EOM_wf(time+m_timestep/2.0,temp_f,arg);
        temp_f.clear();
        for (int i=0;i<dimension;i++){
            k2.push_back(m_timestep*temp_i[i]);
            temp_f.push_back(wf[i]+k2[i]/2.0);
        }

        //k3
        temp_i=EOM_wf(time+m_timestep/2.0,temp_f,arg);
        temp_f.clear();
        for (int i=0;i<dimension;i++){
            k3.push_back(m_timestep*temp_i[i]);
            temp_f.push_back(wf[i]+k3[i]);
        }

        //k4 and result
        temp_i=EOM_wf(time+m_timestep,temp_f,arg);
        temp_f.clear();
        for (int i=0;i<dimension;i++){
            wf_f.push_back(wf[i]+(1.0/6.0)*(k1[i]+2.0*(k2[i]+k3[i])+m_timestep*temp_i[i]));
        }
        return wf_f;
    }

 

// desnity
   vector <vector <complex <double>>> rk4_density (double time,vector <vector <complex <double>>> rho, vector <complex <double>> arg){
       vector <vector <complex <double>>> k1,k2,k3,k4;
       int n=rho.size();
       vector <vector <complex<double>>> temp(n,vector<complex<double>>(n,0.0));
       //k1
        k1=EOM_DM(time,rho,arg);
        for (int i=0;i<n;i++){
            for (int j=0;j<n;j++){
                temp[i][j]=rho[i][j]+m_timestep*k1[i][j]/2.0;
            }
        }

        //k2
        k2=EOM_DM(time+m_timestep/2.0,temp,arg);
        for (int i=0;i<n;i++){
            for (int j=0;j<n;j++){
                temp[i][j]=rho[i][j]+m_timestep*k2[i][j]/2.0;
            }
        }
        //k3
        k3=EOM_DM(time+m_timestep/2.0,temp,arg);
        for (int i=0;i<n;i++){
            for (int j=0;j<n;j++){
                temp[i][j]=rho[i][j]+m_timestep*k3[i][j];
            }
        }

        //k4
        k4=EOM_DM(time+m_timestep,temp,arg);
        for (int i=0;i<n;i++){
            for (int j=0;j<n;j++){
                temp[i][j]=rho[i][j]+(m_timestep/6.0)*(k1[i][j]+2.0*k2[i][j]+2.0*k3[i][j]+k4[i][j]);
            }
        }
        return temp;

   }

///evolution
vector <vector <complex<double>>> evolution_wf(vector<complex<double>>wf0,vector<complex<double>>arg){
    vector <vector <complex<double>>> dyna;
    int itout=m_tout/m_timestep;
    for (int i=0;i<m_numsteps;i++){
        wf0=rk4_wavefunction(m_t,wf0,arg);
        if (i%itout==0){
            dyna.push_back(wf0);
        }
        m_t+=m_timestep;
    }
    return dyna;
}

vector<vector <vector <complex<double>>>> evolution_dm(vector <vector <complex<double>>>rho0,vector<complex<double>>arg){
    vector<vector <vector <complex<double>>>> dyna;
    int itout=m_tout/m_timestep;
    for (int i=0;i<m_numsteps;i++){
        rho0=rk4_density(m_t,rho0,arg);
        if (i%itout==0){
            dyna.push_back(rho0);
        }
        m_t+=m_timestep;
    }
    return dyna;
}


};

