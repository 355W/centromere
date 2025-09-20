import sys, os
import pandas as pd
import numpy as np
import glob

current_dir = os.path.dirname(os.path.abspath(__file__))
src_path = os.path.join(current_dir, 'src')
sys.path.insert(0, src_path)

test_case = True #@param {type:"boolean"}
ID = "5LSJ" #@param {type:"string"}
SUBSIZE = 2 #@param ["2", "3"] {type:"raw"}
GET_ALL = True
#It is 1=True, 0=False
if GET_ALL==True:
  GET_ALL=1
else:
  GET_ALL=0
INTERACTIONS = ""
#Check that get all is true if INTERACTIONS are empty
if INTERACTIONS=="":
  GET_ALL=1

USEQ1 = "MSVDPMTYEAQFFGFTPQTCMLRIYIAFQDYLFEVMQAVEQVILKKLDGIPDCDISPVQIRKCTEKFLCFMKGHFDNLFSKMEQLFLQLILRIPSNILLPEDKCKETPYSEEDFQHLQKEIEQLQEKYKTELCTKQALLAELEEQKIVQAKLKQTLTFFDELHNVGRDHGTSDFRESLVSLVQNSRKLQNIRDNVEKESKRLKIS" #@param {type:"string"}
ST1 = 1 #@param ["0", 1","2", "3","4","5","6","7","8","9","10"] {type:"raw"}
USEQ2 = "MTISRVKLLDTMVDTFLQKLVAAGSYQRFTDCYKCFYQLQPAMTQQIYDKFIAQLQTSIREEISDIKEEGNLEAVLNALDKIVEEGKVRKEPAWRPSGIPEKDLHSVMAPYFLQQRDTLRRHVQKQEAENQQLADAVLAGRRQVEELQLQVQAQQQAWQALHREQRELVAVLREPE" #@param {type:"string"}
ST2 = 1 #@param ["0", 1","2", "3","4","5","6","7","8","9","10"] {type:"raw"}
USEQ3 = "MGTLQKCFEDSNGKASDFSLEASVAEMKEYITKFSLERQTWDQLLLHYQQEAKEILSRGSTEAKITEVKVEPMTYLGSSQNEVLNTKPDYQKILQNQSKVFDCMELVMDELQGSVKQLQAFMDESTQCFQKVSVQLGKRSMQQLDPSPARKLLKLQLQNPPAIHGSGSGSCQHHHHHH" #@param {type:"string"}
ST3 = 1 #@param ["0", 1","2", "3","4","5","6","7","8","9","10"] {type:"raw"}
USEQ4 = "MGQAWQEASDNCFMDSDIKVLEDQFDEIIVDIATKRKQYPRKILECVIKTIKAKQEILKQYHPVVHPLDLKYDPDPAPHMENLKCRGETVAKEISEAMKSLPALIEQGEGFSQVLR" #@param {type:"string"}
ST4 = 1 #@param ["0", 1","2", "3","4","5","6","7","8","9","10"] {type:"raw"}
USEQ5 = "GPLGSMAASGLDHLKNGYRRRFCRPSRARDINTEQGQNVLEILQDCFEEKSLANDFSTNSTKSVPNSTRKIKDTCI" #@param {type:"string"}
ST5 = 1 #@param ["0", 1","2", "3","4","5","6","7","8","9","10"] {type:"raw"}

#Create DFs
USEQS, CHAINS = pd.DataFrame(), pd.DataFrame()
ALPHABET='ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz'
USEQS['Sequence']=[x for x in [USEQ1, USEQ2, USEQ3, USEQ4, USEQ5] if len(x)>0]
USEQS['SeqID']=np.arange(1,len(USEQS)+1)
USEQS['Stoichiometry']=[ST1, ST2, ST3, ST4, ST5][:len(USEQS)]
chain_useqs = []
for ind,row in USEQS.iterrows():
  chain_useqs.extend([row.SeqID]*row.Stoichiometry)
CHAINS['Useq']=chain_useqs
CHAINS['Chain']=[x for x in ALPHABET[:len(CHAINS)]]

OUTDIR="D:/学习资料/大创/model/MoLPC-master/content"




#@title Step 3: ASSEMBLY PIPELINE
#@markdown Prepare the assembly
COMPLEXDIR='content/'+ID+'/complex' #Where all the output for the complex assembly will be directed
PAIRDIR='content/'+ID+'/pairs'
META='content/'+ID+'/meta.csv' #where to write all interactions
from complex_assembly import prepare_assembly_colab

##Rewrite AF predicted complexes to have proper numbering and chain labels
files = glob.glob('content/'+ID+'/'+'*.pdb')
if len(files)>0:
    for pdbname in files:
        chains = prepare_assembly_colab.read_all_chains_coords(pdbname)
        subid = pdbname.split('\\')[-1]
        print(subid)
        chain_names = subid.split('_')[-1]
        chain_names = chain_names.split('.')[0]
        print(chain_names)
        #Rewrite the files
        prepare_assembly_colab.write_pdb_chain_labels(chains, chain_names, OUTDIR+'/'+ID+'/'+subid)


#Copy the predictions to reflect all chains
prepare_assembly_colab.copy_uints(ID, OUTDIR,'content/'+ID+'/', USEQS,INTERACTIONS, CHAINS, GET_ALL, SUBSIZE)

prepare_assembly_colab.get_all_pairs('content/'+ID+'/', PAIRDIR, INTERACTIONS, GET_ALL, META)


META_DF=pd.read_csv(META)
CHAIN_SEQS=pd.read_csv(os.path.join(OUTDIR, ID, ID+'_chains.csv'))
from complex_assembly import mcts_colab
mcts_colab.assemble(META_DF, PAIRDIR, OUTDIR+'/'+ID+'/plddt/', USEQS, CHAIN_SEQS, COMPLEXDIR)