#include <iostream>
#include <string>
#include <vector>
#include <cmath>
#include <fstream> // For file handling
#include <iomanip> // For formatting
#include "QM.cpp"
using namespace std;



vector <vector <complex <double>>> Hamiltonian(double time,vector<complex<double>>param){
    vector <vector <complex <double>>> H((int)real(param[0]),vector<complex<double>>((int)real(param[0]),0.0));
    H[0][0]=param[1]/2.0;
    H[1][1]=-param[1]/2.0;
    H[0][1]=param[2]+0.1*cos(time*0.03)*exp(-pow(time-20.0,2)/36);
    H[1][0]=param[2]+0.1*cos(time*0.03)*exp(-pow(time-20.0,2)/36);
    return H;
}


int main(){
    double energ,coupl,t,timestep,tout;
    int i,n,ndim;
    vector <complex<double>> argu,wf;
    ndim=2; 
    energ=0.0; 
    coupl=0.1;
    timestep=0.01;
    tout=0.3;
    n=80000;
    argu.push_back(ndim);
    argu.push_back(energ);
    argu.push_back(coupl);
    wf.push_back((0.0+0.0i));
    wf.push_back((1.0+0.0i));
    t=0.0;
    QD dynamic(n,t,timestep,tout,wf,1);
    dynamic.set_Hamiltonian(Hamiltonian);
    dynamic.evolution(argu);
    vector <vector<complex<double>>> dynamics=dynamic.dynamics_WF.results;
   
    ofstream file("wf_dynamics.dat");
    // Check if the file opened successfully
    if (!file.is_open()) {
        cerr << "Error: Could not open the file!" << endl;
        return 1;
    }
    int nn=dynamics.size();
    double tim=tout;
    for (i=0;i<nn;i++){
        file<<tim<<setw(15)
        <<real(dynamics[i][0]*conj(dynamics[i][0]))<<setw(15)
        <<real(dynamics[i][1]*conj(dynamics[i][1]))<<setw(15)<<endl;
        tim+=tout;
    }
    file.close();
    ///density dynamics
    int dm_dim=2;
    vector <vector<complex<double>>> Dens(dm_dim,vector<complex<double>>(dm_dim,0.0));
    Dens[0][0]={1.0,0.0};
    Dens[0][1]={0.0,0.0};
    Dens[1][0]={0.0,0.0};
    Dens[1][1]={0.0,0.0};
    QD dynamics_DM(n,t,timestep,tout,Dens,2);
    dynamics_DM.set_Hamiltonian(Hamiltonian);
    dynamics_DM.evolution(argu);
    vector<vector<vector<complex<double>>>>dyn_dm=dynamics_DM.dynamics_DM.results;
    ofstream file2("DM_dynamics.dat");
    // Check if the file opened successfully
    if (!file2.is_open()) {
        cerr << "Error: Could not open the file!" << endl;
        return 1;
    }
     nn=dyn_dm.size();
     tim=tout;
     for(i=0;i<nn;i++){
        file2<<tim<<setw(15);
        for (int j=0;j<dm_dim;j++){
            for (int k=0;k<dm_dim;k++){
                if(k==j){
                    file2<<real(dyn_dm[i][j][k])<<setw(15)<<imag(dyn_dm[i][j][k])<<setw(15);
                }
                else{
                    file2<<real(dyn_dm[i][j][k])<<setw(15)<<imag(dyn_dm[i][j][k])<<setw(15);
                }
            }
        }
        file2<<endl;
        tim+=tout;
     }

     file2.close();

    return 0;
}