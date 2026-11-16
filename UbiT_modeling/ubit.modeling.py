from __future__ import print_function

import IMP
import IMP.core
import IMP.pmi.restraints.crosslinking
import IMP.pmi.restraints.stereochemistry
import IMP.pmi.tools
import IMP.pmi.samplers
import RMF
import IMP.rmf
import ihm.cross_linkers
import IMP.pmi.macros
import IMP.pmi.topology

#import tutorial_util
#import pylab

import sys
import numpy as np
import os
import collections


import warnings
warnings.filterwarnings('ignore')

sys.stdout.flush()

#samiran start
import IMP.npc
import IMP.pmi.restraints

class ZLowerRestraint(IMP.pmi.restraints.RestraintBase):
    """Soft restraint keeping a molecule's beads above a z lower bound."""
    def __init__(self, root_hier, molecule, lower_bound=0.0,
                 consider_radius=True, sigma=4.0, weight=1.0, label=None):
        model = root_hier.get_model()
        super().__init__(model, label=label, weight=weight)
        ps = IMP.atom.Selection(root_hier,
                                molecule=molecule).get_selected_particles()
        r = IMP.npc.ZAxialPositionLowerRestraint(
                model, ps, lower_bound, consider_radius, sigma)
        self.rs.add_restraint(r)


class SurfaceRestraint(IMP.pmi.restraints.RestraintBase):
    def __init__(self, root_hier, molecule, residues, radius=0.0,
                 weight=1.0, target=None, label=None):
        model = root_hier.get_model()
        super().__init__(model, label=label, weight=weight)

        # Harmonic potential with minimum at 0 and spring constant weight
        uf = IMP.core.Harmonic(radius,weight) #radius
        # Score on distance to the fixed point
        ss = IMP.core.DistanceToSingletonScore(uf, target)
        # Ib_particle is the particle defining the rigid body
        ps = []
        for r in residues:
            ps += IMP.atom.Selection(root_hier,molecule=molecule, residue_index=r).get_selected_particles()
        
        sc = IMP.container.ListSingletonContainer(model, ps)
        
        r = IMP.container.SingletonsRestraint(ss, sc, label )
        
        self.rs.add_restraint(r)

class OutOfSurfaceRestraint(IMP.pmi.restraints.RestraintBase):
    def __init__(self, root_hier, molecule, residues, dof, radius=0.0,
                 weight=1.0, target=None, label=None):
        model = root_hier.get_model()
        super().__init__(model, label=label, weight=weight)

        # Harmonic potential with minimum at 0 and spring constant weight
        uf = IMP.core.HarmonicLowerBound(radius,weight) #radius
        # Score on distance to the fixed point
        ss = IMP.core.DistanceToSingletonScore(uf, target)
        # Ib_particle is the particle defining the rigid body
        ps = []
        for r in residues:
            ps += IMP.atom.Selection(root_hier,molecule=molecule, residue_index=r).get_selected_particles()
        
        ps += dof.get_flexible_beads()

        sc = IMP.container.ListSingletonContainer(model, ps)
        
        r = IMP.container.SingletonsRestraint(ss, sc, label )
        
        self.rs.add_restraint(r)


# samiran end
# Then setup the relevant paths of the input files

# In[2]:
try:
    import IMP.mpi
    print('ReplicaExchange: MPI was found. Using Parallel Replica Exchange')
    rex_obj = IMP.mpi.ReplicaExchange()
except ImportError:
    print('ReplicaExchange: Could not find MPI. Using Serial Replica Exchange')
    rex_obj = IMP.pmi.samplers._SerialReplicaExchange()

replica_number = rex_obj.get_my_index()
print("Replica number =", replica_number)

if len(sys.argv)>1:
   datadirectory=sys.argv[1]
else:
   datadirectory = "data/"


# samiran start
if len(sys.argv)>2:
   topologyfilename=sys.argv[2]
else:
   topologyfilename="topology.txt"

if len(sys.argv)>3:
   crosslinkfile=sys.argv[2]
else:
   crosslinkfile="ubxlinks.csv"

xl_weight = 0.1
output_prefix=f"out"
step=int(1)


topology_file = datadirectory+topologyfilename
output_dir='.'
output_directory='%s/%s_output_%d/'%(output_dir,output_prefix, step)

# samiran end


# Initialize IMP model
m = IMP.Model()

# Read in the topology file.  
# Specify the directory wheere the PDB files, fasta files and GMM files are
topology = IMP.pmi.topology.TopologyReader(topology_file, 
                                  pdb_dir=datadirectory, 
                                  fasta_dir=datadirectory, 
                                  gmm_dir=datadirectory)

# Use the BuildSystem macro to build states from the topology file
bs = IMP.pmi.macros.BuildSystem(m)


# Each state can be specified by a topology file.
bs.add_state(topology)

root_hier, dof = bs.execute_macro(max_rb_trans=4.0, 
                                  max_rb_rot=0.3, 
                                  max_bead_trans=4.0, 
                                  max_srb_trans=4.0,
                                  max_srb_rot=0.3)

import IMP.pmi.plotting
import IMP.pmi.plotting.topology

#IMP.pmi.plotting.topology.draw_component_composition(dof)

fixed_particles=[]
for prot in ["UbiF", "UbiJ","UbiI","UbiG","UbiE","UbiK","UbiH",]:
    fixed_particles+=IMP.atom.Selection(root_hier,molecule=prot).get_selected_particles()
    

# Fix the Corresponding Rigid movers and Super Rigid Body movers using dof
# The flexible beads will still be flexible (fixed_beads is an empty list)!
fixed_beads,fixed_rbs=dof.disable_movers(fixed_particles,
                                         [IMP.core.RigidBodyMover,IMP.pmi.TransformMover])

# Shuffle the rigid body configuration of only the molecules we are interested in (Rpb4 and Rpb7)
# but all flexible beads will also be shuffled.
IMP.pmi.tools.shuffle_configuration(root_hier,                                       
                                        max_translation=300,
                                        verbose=True,
                                        cutoff=5.0,
                                        niterations=100,
                                        excluded_rigid_bodies=fixed_rbs)


outputobjects = [] # reporter objects...output is included in the stat file


# Connectivity keeps things connected along the backbone (ignores if inside same rigid body)
mols = IMP.pmi.tools.get_molecules(root_hier)
for mol in mols:
    molname=mol.get_name()        
    IMP.pmi.tools.display_bonds(mol)
    cr = IMP.pmi.restraints.stereochemistry.ConnectivityRestraint(mol,scale=1.0)
    cr.set_label(molname)
    cr.add_to_model()
    outputobjects.append(cr)


# #### Excluded Volume Restraint <a name="Excluded_Volume_Restraint_4"></a>


ev = IMP.pmi.restraints.stereochemistry.ExcludedVolumeSphere(
                                         included_objects=root_hier,
                                         resolution=1)
ev.add_to_model()         # add to scoring function
outputobjects.append(ev)  # add to output


# We then initialize a CrossLinkDataBase that uses a keywords converter to map column to information.
# The required fields are the protein and residue number for each side of the crosslink.
xldbkwc = IMP.pmi.io.crosslink.CrossLinkDataBaseKeywordsConverter()
xldbkwc.set_protein1_key("Protein1")
xldbkwc.set_protein2_key("Protein2")
xldbkwc.set_residue1_key("Residue1")
xldbkwc.set_residue2_key("Residue2")
xldbkwc.set_id_score_key("Score")

xl1 = IMP.pmi.io.crosslink.CrossLinkDataBase(xldbkwc)
xl1.create_set_from_file(datadirectory+crosslinkfile)
xl1.set_name("WHOLE")


# Now, we set up the restraint.
xl1rest = IMP.pmi.restraints.crosslinking.CrossLinkingMassSpectrometryRestraint(
                                   root_hier=root_hier, # The root hierarchy
                                  database=xl1,         # The XLDB defined above
                                  length=21.0,          # Length of the linker in angstroms
                                 slope=0.002,           # A linear term that biases XLed
                                                        # residues together
                                   resolution=1.0,      # Resolution at which to apply the restraint.
                                                        # Either 1 (residue) or 0 (atomic)
                                   label="XL", linker=ihm.cross_linkers.dss,         # Used to label output in the stat file
                                   weight=xl_weight)          # Weight applied to all crosslinks
                                                        # in this dataset
xl1rest.add_to_model()
outputobjects.append(xl1rest)

# samiran start

# Surface restraint
sr = SurfaceRestraint(root_hier,
                      molecule="UbiT",
                      residues=[ 69, 144],
                      radius=60.0,
                      weight=0.1,
                      target=IMP.algebra.Vector3D(-1.0, 2.0, -15.0),
                      label="UbiT_s")
sr.add_to_model()            # now this works (inherited from RestraintBase)
outputobjects.append(sr)     # now safe -> shows up in stat file



## Out of surface restraint
osr = OutOfSurfaceRestraint(root_hier,
                      molecule="UbiT",
                      residues=[ 112],
                      dof=dof,
                      radius=60.0,
                      weight=0.1,
                      target=IMP.algebra.Vector3D(-1.0, 2.0, -15.0),
                      label="osr")
osr.add_to_model()            # now this works (inherited from RestraintBase)
outputobjects.append(osr)     # now safe -> shows up in stat file
# samiran end

quick=False
if not quick:
    # total number of saved frames
    num_frames = 500000

    print("Replica", replica_number, "output_directory =", output_directory)

    # This object defines all components to be sampled as well as the sampling protocol
    mc1=IMP.pmi.macros.ReplicaExchange0(m,
              root_hier=root_hier,                         # The root hierarchy
              #monte_carlo_sample_objects=dof.get_movers()+xl1rest.get_movers(), # All moving particles and parameters
              monte_carlo_sample_objects=dof.get_movers(),
              rmf_output_objects =outputobjects,            # Objects to put into the rmf file
              output_objects =outputobjects,            # Objects to put into the stat file
              monte_carlo_temperature=1.0,   
              replica_exchange_minimum_temperature=1.0,
              replica_exchange_maximum_temperature=2.5,              
              simulated_annealing=False,
              #number_of_best_scoring_models=10,
              number_of_best_scoring_models=0,
              monte_carlo_steps=10,
              number_of_frames=num_frames,
              save_coordinates_mode="25th_score",
              stat_file_name_suffix="stat",
              best_pdb_name_suffix="model",
              rmf_dir="rmfs/",
              best_pdb_dir="pdbs/",
              global_output_directory=output_directory)

    # Start Sampling
    mc1.execute_macro()
