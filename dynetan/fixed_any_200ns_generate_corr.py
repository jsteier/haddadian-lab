#!/usr/bin/env python
# coding: utf-8

# # Generalized Network Analysis Tutorial - Step 2
# 
# In the second part of our generalized network analysis tutorial, the user is presented with another jupyter notebook where all the correlation maps calculated in the first part can be translated into molecular visualizations or plots. This notebook is intended to provide a starting point for interactive data analysis. Here, we provide an opportunity for users more comfortable with python programming to tailor the analysis to their specific scientific questions.
# 
# We make extensive use of **Pandas** data frames to analyze results from network data and community detection. We also use **NGL View** to create interactive visualizations of optimal paths and network nodes. Finally, the R-Python bridge provided by **rpy2** is also used to exemplify the creation of plots with the `ggplot2` package, matching colors between plots and VMD visualizations.
# 
# The last part of this tutorial, **Step 3**, creates the necessary files to visualize and render publication-quality figures using VMD.

# In[1]:


# Load the python package
import argparse
import dynetan as dna

from dynetan.toolkit import getNodeFromSel, getSelFromNode, getNGLSelFromNode
from dynetan.toolkit import getPath, getCartDist
from dynetan.viz import getCommunityColors, viewPath, prepTclViz
from dynetan.viz import showCommunityByID, showCommunityByNodes, showCommunityByTarget

#from numpy.linalg import norm
from itertools import islice
from collections import defaultdict
from scipy import stats

import os
import MDAnalysis as mda
import pandas as pd
import numpy as np
import scipy as sp
import networkx as nx

# For visualization
import nglview    as nv
import ipywidgets as widgets


# In[2]:


parser = argparse.ArgumentParser(description="Specify prefix, run files.")
parser.add_argument("tcr_prefix", type=str, help="TCR Prefix #")

args = parser.parse_args()

data_prefix = args.tcr_prefix

###########################


dnad = dna.datastorage.DNAdata()


# In[3]:


# Allows better plotting inside jupyter notebooks
#get_ipython().run_line_magic('matplotlib', 'notebook')


# In[4]:


#get_ipython().run_line_magic('load_ext', 'rpy2.ipython')


# In[5]:


# Make sure all the following packages are installed in your R distribution

#get_ipython().run_line_magic('R', 'require(data.table)')
#get_ipython().run_line_magic('R', 'require(ggplot2)')
#get_ipython().run_line_magic('R', 'require(ggrepel)')
#get_ipython().run_line_magic('R', 'require(gdata)')
#get_ipython().run_line_magic('R', 'require(RColorBrewer)')
#get_ipython().run_line_magic('R', 'require(colorRamps)')
#get_ipython().run_line_magic('R', 'require(rPref)')


# ## Files and system definitions
# 
# Ensure all the paths are the same as in the **Step 1** notebook (named `Tutorial-Step_1-ProcessTrajectory.ipynb`). Also, you might want to have analysis results saved to a new location, to avoid mixing results of different systems. If you are copying this tutorial to adapt to your own system, be careful to select new paths. 

# In[6]:


dataDir = "./" + data_prefix + "_dna"

# Path where results will be written (you may want plots and data files in a new location)
workDir = dataDir + "/AnalysisResults"

fileNameRoot = data_prefix + "_dna"
fullPathRoot = os.path.join(dataDir, fileNameRoot)

# Define the segID of the Ligand being studied.
ligandSegID = "EP1"


# In[7]:


# Creates the workdirectory, and Plots directory.
#import os
if not os.path.exists(workDir):
    os.makedirs(workDir)

if not os.path.exists(os.path.join(workDir, "Plots")):
    os.makedirs(os.path.join(workDir, "Plots"))


# ## Load the Data

# In[8]:


dnad.loadFromFile(fullPathRoot)


# In[9]:


print(dnad.numWinds)


# If we chose to write a reduced trajectory of our system at the end of Step 1, we can recreate the dnad.nodesAtmSel structure to easily select parts of our system based on node indices. This is mainly used for visualizations but can power future analysis.

# In[10]:


dcdVizFile = fullPathRoot + "_reducedTraj.dcd"
pdbVizFile = fullPathRoot + "_reducedTraj.pdb"

workUviz = mda.Universe(pdbVizFile, dcdVizFile)

# We add this to the object for ease of access.
dnad.nodesAtmSel = workUviz.atoms[ dnad.nodesIxArray ]


# Now we create variables to easily access the nodes associated with the OMP ligand.

# In[11]:


trgtNodes = getNodeFromSel("segid " + ligandSegID, dnad.nodesAtmSel, dnad.atomToNode)
trgtNode = getNodeFromSel("segid " + ligandSegID + " and name CA", dnad.nodesAtmSel, dnad.atomToNode)
print(trgtNodes, trgtNode)


# ## Analyze Communities 
# We keep the communities that have more than 1% of nodes in all windows. Then we group communities across replicas by largest intersection. This is needed because we cannot guarantee that the same community will be assigned the same ID in different windows of the same simulation.
# 
# We finally rank the communities by modularity.

# In[12]:


import networkx.algorithms.community.quality as nxquality

# Creates a list of windows and order them according to graph modularity.
windModul = []
for window in range(dnad.numWinds):
    modul = nxquality.modularity(dnad.nxGraphs[window], 
                         [ set(nodesList) for nodesList in dnad.nodesComm[window]["commNodes"].values()])
    windModul.append((window, modul))
    
windModul.sort(key=lambda x:x[1], reverse=True)

# Keep the window with the highest modularity as a reference for community matching
refWindow = windModul[0][0]

for wind, mod in windModul:
    print( "Window {} has modularity {:1.4f}.".format(wind, mod) )


# In[13]:


cutoff = max(10, np.ceil(0.01*dnad.numNodes))

def matchComm(mCommID, mWindow, refWindow, dnad, cutoff=1):
    """
    Returns the community ID for the reference window that has the largest
    intersection with the matching community at the matching window.
    Communities at the reference window with less than *cutoff* percent of nodes
    are ignored.
    """
    
    trgtComm = -1
    intersectSize = 0
    for commID in dnad.nodesComm[refWindow]["commOrderSize"]:
        # Skip community if it has less than one percent of the nodes.
        commSize = len(dnad.nodesComm[refWindow]["commNodes"][commID])
        if commSize < cutoff:
            continue
        
        tmpSize = len( set(dnad.nodesComm[refWindow]["commNodes"][commID]).intersection( 
            set(dnad.nodesComm[mWindow]["commNodes"][mCommID]) ) )
        
        # Selects the largets intersection
        if intersectSize < tmpSize:
            intersectSize = tmpSize
            trgtComm = commID
    
    return trgtComm, intersectSize

print("Using reference window {0} with highest modularity {1:<1.4}".format(*windModul[0]))

communities = defaultdict(list)
for window in range(dnad.numWinds):
    for commID in dnad.nodesComm[window]["commOrderSize"]:
        
        # Skip community if it has less than one percent of the nodes.
        commSize = len(dnad.nodesComm[window]["commNodes"][commID])
        if commSize < cutoff:
            continue
        
        matchID, interSize = matchComm(commID, window, refWindow, dnad, cutoff)
        
        communities[matchID].append( (commID, interSize, window) )
        
communities = {key:val for (key,val) in communities.items() }
communities.keys()

# Creates a list of communities ID from the dictionary keys
# Orders the keys according to mean intersection size over all windows.
tmpList = []
for key,val in communities.items():
    tmpList.append((key, np.mean([pair[1] for pair in val]), len(val)))
tmpList.sort(key=lambda x:x[1], reverse=True)
tmpList

# Creates a pandas data frame for plotting and analysis
commList = []
genCommID = 0
for key in [x[0] for x in tmpList]:
    val = communities[key]
    for valList in val:
        commList.append( [genCommID, *valList ] )
    genCommID += 1

commDF = pd.DataFrame(data=commList, columns=["genCommID","commID","interSize","Window"])


# In[14]:


# Changes "genCommID" for communities that are matched to the same community in the reference window.
c = commDF.groupby(["genCommID","Window"]).cumcount()
c *= 0.1
commDF[ "genCommID" ] += c


# In[15]:


# Creates a NumPy 2D array to organize data and transform it in a pandas DF.
# Not pretty but its pynthon...
nodeCommNP = np.empty([dnad.numNodes, dnad.numWinds])
nodeCommNP.fill(-1)

#Group by general community ID
grpBy = commDF.groupby("genCommID")
for genCommID, group in grpBy:
    for winIndx,commID in group[["Window","commID"]].values:
        for node in range(dnad.numNodes):
            if dnad.nxGraphs[winIndx].nodes[node]["modularity"] == commID:
                nodeCommNP[node, winIndx] = genCommID


# In[16]:


# Removes nodes that were not classified in a "big-nough" (bigger than 1%) cluster in *any* window.
nodeCommDF = pd.DataFrame(data=nodeCommNP,columns=["Window"+str(i) for i in range(dnad.numWinds)])
nodeCommDF["Node"] = [i for i in range(dnad.numNodes)]
nodeCommDF = nodeCommDF[ nodeCommDF.min(1) >= 0]
# So we don't get "blank"/empty areas in the plot
nodeCommDF["NodePlot"] = [i for i in range(len(np.unique(nodeCommDF["Node"])))]


# In[17]:


# Checks that target nodes are classified in ALL windows
nodeCommDF.loc[ nodeCommDF["Node"].isin(trgtNodes) ]


# In[18]:


# Melts for plotting.
nodeCommDFmelt = nodeCommDF.melt(id_vars=["Node","NodePlot"], value_name="Cluster", var_name="Window")
# Makes it easier to plot
nodeCommDFmelt["Cluster"] = nodeCommDFmelt["Cluster"].astype('category')
# Makes it easier to plot
for i in range(dnad.numWinds):
    nodeCommDFmelt.replace("Window"+str(i),i, inplace=True)


# In[19]:


nodeCommDFmelt.loc[nodeCommDFmelt["Node"].isin(trgtNodes)].groupby("Node")["Cluster"].apply(np.unique)


# In[20]:


trgtClusters = np.unique( nodeCommDFmelt.loc[nodeCommDFmelt["Node"].isin(trgtNodes), "Cluster"].values )
trgtClusters


# In[21]:


# Add readable info to nodes
def getTagStr(i):
    # Store atom names for residues with multiple nodes
    if len(getNodeFromSel( getSelFromNode(i, dnad.nodesAtmSel), dnad.nodesAtmSel, dnad.atomToNode)) > 1:
        atmStr = ":" + dnad.nodesAtmSel.atoms[i].name
    else:
        atmStr = ""
        
    retStr = dnad.nodesAtmSel.atoms[i].resname.capitalize() + \
            ":" + str(dnad.nodesAtmSel.atoms[i].resid) + \
            atmStr + \
            "_" + dnad.nodesAtmSel.atoms[i].segid
            
    return retStr

nodeCommDFmelt['resid']     = np.vectorize(getTagStr)(nodeCommDFmelt["Node"])


# In[22]:


# Write data for Ploting (plots from ggplot in R are much better!)
nodeCommDFmelt.to_csv(os.path.join(workDir, "cluster.csv"),index=False)


# In[23]:


# Get all nodes that make contact with target nodes in any window
contactNodes = np.unique( np.where( dnad.corrMatAll[:,trgtNodes,:] > 0 )[2] )
contactNodesTrgts = list(trgtNodes)
for node in contactNodes:
    if len( set(trgtClusters).intersection( 
            set(np.unique(nodeCommDFmelt.loc[ nodeCommDFmelt["Node"] == node].Cluster)) ) ) :
        contactNodesTrgts.append(node)

# Save data to file
pd.DataFrame(contactNodesTrgts, columns=["contactNodesTrgts"]).to_csv(
    os.path.join(workDir, "contactNodesTrgts.csv"),index=False)

pd.DataFrame(trgtNodes, columns=["trgtNodes"]).to_csv(
    os.path.join(workDir, "trgtNodes.csv"),index=False)


# ### Prepare pandas data frame with community data

# In[24]:


# Prepares variable names for multi-system comparisons. In this tutorial, we only have one system.
#system1 = "TCR" + data_prefix
#cDF = nodeCommDFmelt
#cDF["system"] = system1
#refWindow1 = refWindow


# In[25]:


# Loads VMD-compatible color scales to match community colors in R plots, NGLView, and VMD figures.
#comColorScale = getCommunityColors()


# In[26]:


#get_ipython().run_cell_magic('R', '-i workDir,refWindow,comColorScale -w 800 -h 450', 'TCR <- "TCR11"\nlibrary(data.table)\n\n# Define the data path\ndataPath <- file.path(workDir, "cluster.csv")\n\n# Load the data\ndt <- fread(dataPath)\ndt$Chain <- sapply(strsplit(dt$resid, "_"), "[", 2)\ndt[, freq := .N, by = .(Cluster, Chain)]\n\n# Define the chains you\'re interested in\nchains <- c("AP1", "BP1", "CP1", "DP1", "EP1")\nclusterIDs <- c()\n\n# Loop over each chain and append the unique Cluster values in descending order of freq\nfor (chain in chains) {\n    indv_list <- dt[Chain == chain][order(freq, decreasing = TRUE), unique(Cluster)]\n    # Collect first two items of each chain without overwriting clusterIDs\n    clusterIDs <- c(clusterIDs, indv_list[1:2])\n}\n\n# Get unique cluster IDs\nclusterIDs <- unique(clusterIDs)\n\n# Find remaining unique cluster IDs not yet included in clusterIDs\nallUniqueClusters <- unique(dt$Cluster)\nremainingClusters <- setdiff(allUniqueClusters, clusterIDs)\n\n# Append remaining clusters to clusterIDs\nclusterIDs <- c(clusterIDs, remainingClusters)\n\n# Separate integers and decimals\nintegers <- clusterIDs[clusterIDs %% 1 == 0]\ndecimals <- clusterIDs[clusterIDs %% 1 != 0]\n\n# Combine integers first, followed by decimals\nsortedClusterIDs <- c(integers, decimals)\n\n# Create the key matrix with renumbered clusters\nlen <- length(sortedClusterIDs)\nkey <- matrix(c(sortedClusterIDs, replicate(len, 0)), nrow = 2, byrow = TRUE)\n\n# Renumber function for clusters\nrenumber <- function(p) {\n    for (i in 1:len) {\n        if (p[1,i] %in% integers) {\n            p[2,i] <- i - 1\n        } else if (p[1,i] %in% decimals) {\n            umbrella <- which(floor(p[1,i]) == key[1, ])\n            p[2,i] <- p[2, umbrella] + (p[1,i] %% 1)\n        } else {\n            p[2,i] <- -99\n        }\n    }\n    return(p)\n}\n\n# Apply renumbering\nkey <- renumber(key)\n\n# Map clusters to new values in dt\ndt$Cluster_new <- sapply(dt$Cluster, function(x) {\n  idx <- match(x, key[1, ])\n  if (!is.na(idx)) {\n    key[2, idx]\n  } else {\n    NA\n  }\n})\n\n# Save modified data to CSV\nwrite.csv(dt, file.path(workDir, paste0(TCR, "_cluster_mod.csv")), row.names = FALSE)\nwrite.csv(key, file.path(workDir, paste0(TCR, "_cluster_key.csv")), row.names = FALSE)\n\n# Return modified data frame and key\ndt\nkey\n')


# In[27]:


#get_ipython().run_cell_magic('R', '-i workDir,refWindow,comColorScale -o colorValues,clusterIDs -w 800 -h 450', '\n#dataPath = file.path(workDir, "cluster.csv")\ndataPath = file.path(workDir, paste0(TCR, "_cluster_mod.csv"))\n\ndt <- fread(dataPath)\n#clusterIDs = dt[, unique(Cluster)]\nclusterIDs = dt[, unique(Cluster_new)]\n\ncolourCount = length(unique(dt$Cluster_new))\n\n# We only have 50 availabl colors\ncolourCount <- min(colourCount,50)\n\nrgbCodes <- data.table(comColorScale)\n\ncolorValues <- sapply(seq(colourCount), function(x) rgb(rgbCodes[x, .(R,G,B) ],  maxColorValue = 255) )\n\n#setorder(dt, Cluster_new)   \n#colorValues = setNames(colorValues, dt[, unique(Cluster_new)])\ncolorValues = setNames(colorValues, dt[, key[2,]])\n           \n\nprint(paste("Creating palette for",colourCount,"clusters"))\ncolorValues\n')


# In[28]:


# Builds a color dictionary from the cluster color scale built in R
#colorValDict = {}
#colorValDictRGB = {}
#for key,val in zip(clusterIDs, list(colorValues)):
#    colorValDict[key] = val

#for key,val in colorValDict.items():
#    colorValDictRGB[key] = tuple(int(val.lstrip('#')[i:i+2], 16) for i in (0, 2 ,4))

#colorValDictRGB


# In[29]:


#cDF
#colorValDictRGB


# In[30]:


#plotFilePrefix = "TCR" + data_prefix


# In[31]:


#get_ipython().run_cell_magic('R', '-i workDir,plotFilePrefix -w 800 -h 450', '#time = 100\n\n#dataPath = file.path(workDir, "cluster.csv")\ndataPath = file.path(workDir, paste0(TCR, "_cluster_mod.csv"))\nplotPath = file.path(workDir, paste0("Plots/", plotFilePrefix, "Clusters_Node_vs_Window.png"))\n#dir.create(paste0(workDir,"/Plots"), showWarnings = TRUE, recursive = FALSE)\n\ndt <- fread(dataPath)\ndt <- dt[,.(NodePlot,Window,Cluster_new,resid)]\ndt <- dt[, Cluster_new := as.factor(Cluster_new) ]\ndt$Chain <- substring(dt$resid, nchar(dt$resid) - 2, nchar(dt$resid))\n#dt$Time <- dt$Window / max(dt$Window) * 100\n\nhighest_NodePlot<- function(data, chain) {\n  max(data$NodePlot[data$Chain == chain], na.rm = TRUE) + 2\n}\n\n\np <- ggplot(dt) + ggtitle(paste(plotFilePrefix , "Node Cluster vs Window")) +\n    geom_raster(aes(x=NodePlot, y=(Window + 1), fill=Cluster_new)) + \n    scale_fill_manual(values = colorValues) +\n    labs(x="Node/Residue#", y="Window") +\n    theme_bw(base_size=20) +\n\n    geom_vline(xintercept=highest_NodePlot(dt, "AP1"), color ="black", linetype = "longdash", size = 1) +\n    geom_vline(xintercept=highest_NodePlot(dt, "BP1"), color ="black", linetype = "longdash", size = 1) +\n    geom_vline(xintercept=highest_NodePlot(dt, "CP1"), color ="black", linetype = "longdash", size = 1) +\n    geom_vline(xintercept=highest_NodePlot(dt, "DP1"), color ="black", linetype = "longdash", size = 1) \n\nggsave(plotPath, p, device="png")\np\n')


# In[32]:


#get_ipython().run_cell_magic('R', '-i workDir,refWindow,trgtNodes,contactNodesTrgts,plotFilePrefix -w 800 -h 450', '\n#dataPath = file.path(workDir, "cluster.csv")\nplotPath = file.path(workDir, paste0("Plots/",plotFilePrefix, "Clusters_Node_vs_Window_Grouped_ActiveSite.png"))\n\ndataPath = file.path(workDir, paste0(TCR, "_cluster_mod.csv"))\n\n\ndt <- fread(dataPath)\ndt <- dt[,.(Node,Window,Cluster_new,resid)]\ndt <- dt[, Cluster_new := as.factor(Cluster_new) ]\ndt <- dt[, Node := as.factor(Node) ]\nsetorder(dt, Cluster_new, Window)\n\ndt <- dt[ Node %in% contactNodesTrgts, ]\n\ndt <- dt[, resid := sapply(strsplit(resid, "_"), \'[\', 1) ]\n\n# Build base plot\np <- ggplot(dt) + \n    geom_raster(aes(x=Node, y=Window, fill=Cluster_new)) \n\n# Get the actual indices of the nodes in the re-ordered x-axis (grouped by cluster)\ntrgtIndices = data.table(trgt = c(which(dt[Window == refWindow]$Node %in% trgtNodes))  )\n\n# Add intercept lines for target nodes\np <- p + geom_vline(data=trgtIndices, aes(xintercept=trgt), alpha=0.9, linetype = "dashed")\np <- p + geom_hline(aes(yintercept=refWindow), alpha=0.9, linetype = "dashed")\n\n# Finish building plot\np <- p + ggtitle(paste(plotFilePrefix , "Active Site Cluster vs Window, nodes grouped by cluster")) + scale_fill_manual(values = colorValues) +\n    scale_x_discrete(limits=dt[Window == refWindow]$Node, label=dt[Window == refWindow]$resid) +\n    labs(x="Nodes", y="Window") +\n    theme_bw(base_size=20) + \n    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))\n\nggsave(plotPath, p, device="png")\n\np\n')


# In[33]:


#get_ipython().run_cell_magic('R', '-i workDir,refWindow,trgtNode,trgtNodes,plotFilePrefix,ligandSegID -w 600 -h 450', '\ntrgtNode = as.integer(trgtNode)\n\ndataPath = file.path(workDir, paste0(TCR, "_cluster_mod.csv"))\nplotPath = file.path(workDir, paste0("Plots/",plotFilePrefix, "Clusters_Node_vs_Window_Grouped_",ligandSegID,".png"))\n\ndt <- fread(dataPath)\ndt <- dt[,.(Node,Window,Cluster_new,resid)]\ndt <- dt[ Node %in% trgtNodes, ]\ndt <- dt[, Cluster_new := as.factor(Cluster_new) ]\ndt <- dt[, Node := as.factor(Node) ]\ndt <- dt[, Window := as.numeric(Window) ]\ndt <- dt[, resid := sapply(strsplit(resid, "_"), \'[\', 1) ]\ndt <- dt[, resid := as.factor(resid) ]\n\nsetorder(dt, Node, Window)\n\n\n# Build base plot\np <- ggplot(dt) + ggtitle(paste(plotFilePrefix , "Peptide Cluster vs Window")) + \n    geom_raster(aes(x=Node, y=Window + 1, fill=Cluster_new))\n\np <- p + scale_fill_manual(values = colorValues) +\n    scale_x_discrete(limits=as.factor(trgtNodes), labels=dt[ Node %in% as.factor(trgtNodes), unique(resid)]) +\n    #ylim(min(dt$Window), max(dt$Window))+\n    #scale_y_continuous(limits = c(min(dt$Window), max(dt$Window)), na.value = NA) +\n    ylim(min(dt$Window) + 0.5, max(dt$Window) + 1.5) +\n    labs(x="Nodes", y="Window") +\n    theme_bw(base_size=20) + \n    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))\n\nggsave(plotPath, p, device="png")\np\n')


# #  Combine data for Interface and Active Site analysis
# 
# Combines interface edges with label information for plots.
# 
# Creates structure with optimal paths and labels for Active Site analysis, shaping information for interaction between ligand and active site residues.

# In[34]:


dnad.nodeDists


# In[35]:


window = 0

# Gets all pairs of nodes with non-zero correlations
# nonzeroPairs = [(i,j) for i,j in np.asarray(np.where(dnad.corrMatAll[window, :, :] > 0)).T if i < j]
nonzeroPairs = [(i,j) for i,j in np.asarray(np.where(dnad.contactMat > 0)).T if i < j]

distType = 0

carCorMat = [ [i, j, 
               getCartDist(i,j,dnad.numNodes,dnad.nodeDists, 0), 
               getCartDist(i,j,dnad.numNodes,dnad.nodeDists, 1), 
               np.mean(dnad.corrMatAll[:,i,j]),
               stats.sem(dnad.corrMatAll[:,i,j])] 
             for i,j in nonzeroPairs if np.mean(dnad.corrMatAll[:,i,j]) > 0 ]

carCorMat = pd.DataFrame(carCorMat, columns=["i","j","Cart","CartSEM","Corr","CorrSEM"])
carCorMat

def interNode(i,j,dnad):
    # Checks if the pair of nodes exists in the "interNodePairs" 2D array.
    return len( ( dnad.interNodePairs == [i, j] ).all(axis=1).nonzero()[0] )



# In[36]:


carCorMat


# In[37]:


window = 0

# Gets all pairs of nodes with non-zero correlations
# nonzeroPairs = [(i,j) for i,j in np.asarray(np.where(dnad.corrMatAll[window, :, :] > 0)).T if i < j]
nonzeroPairs = [(i,j) for i,j in np.asarray(np.where(dnad.contactMat > 0)).T if i < j]

# Combines cartesian distance and correlation
# We use the mean cartesian distance (0:mean, 1:SEM, 2:Min, 3:Max)
distType = 0
# carCorMat = [ [i, j, 
#                getCartDist(i,j,dnad.numNodes,dnad.nodeDists, distType), 
#                np.mean(dnad.corrMatAll[window,i,j]) ] 
#              for i,j in nonzeroPairs ]
carCorMat = [ [i, j, 
               getCartDist(i,j,dnad.numNodes,dnad.nodeDists, 0), 
               getCartDist(i,j,dnad.numNodes,dnad.nodeDists, 1), 
               np.mean(dnad.corrMatAll[:,i,j]),
               stats.sem(dnad.corrMatAll[:,i,j])] 
             for i,j in nonzeroPairs if np.mean(dnad.corrMatAll[:,i,j]) > 0 ]

carCorMat = pd.DataFrame(carCorMat, columns=["i","j","Cart","CartSEM","Corr","CorrSEM"])

def interNode(i,j,dnad):
    # Checks if the pair of nodes exists in the "interNodePairs" 2D array.
    return len( ( dnad.interNodePairs == [i, j] ).all(axis=1).nonzero()[0] )

# Adds interface information (true/false)
carCorMat["EdgeType"] = carCorMat.apply( lambda x: "Interface" if interNode(x["i"], x["j"], dnad) 
                                        else "Internal" , axis=1)


# In[38]:


# Initialized data frame with pairs of source node (all nodes in the system) and target node (defined above).

dataTmp = []

window = 0
for window in range(dnad.numWinds):
    
    df = pd.DataFrame(np.asarray([ (i,trgt) for trgt in trgtNodes  for i in range(dnad.numNodes)]),
                 columns=["node", "targets"])
    
    df["distances"]  = df.apply( lambda row: dnad.distsAll[window, 
                                                           int(row["node"]), 
                                                           int(row["targets"])], axis=1)
    # Selects the mean distance (0:mean, 1:SEM, 2:Min, 3:Max)
    distType = 0 
    df["cdistances"] = df.apply( lambda row: getCartDist(int(row["node"]), 
                                                         int(row["targets"]), dnad.numNodes, 
                                                         dnad.nodeDists, distType), axis=1)
    # Selects the standard error of the mean distance (0:mean, 1:SEM, 2:Min, 3:Max)
    distType = 1
    df["cdistSEM"] = df.apply( lambda row: getCartDist(int(row["node"]), 
                                                       int(row["targets"]), dnad.numNodes,
                                                       dnad.nodeDists, distType), axis=1)
    df["path"]       = df.apply( lambda row: list(getPath(int(row["node"]), 
                                                          int(row["targets"]), 
                                                          dnad.nodesAtmSel, dnad.preds, win= window)), axis=1)
    df['path_lens']  = df.apply( lambda row: len(row["path"]), axis=1)
#     df["mincdist"]   = df.groupby("node")[["cdistances"]].transform(lambda x: np.min(x) )

    def getTagStr(i):
        return dnad.nodesAtmSel.atoms[i].resname.capitalize() + ":" + str(dnad.nodesAtmSel.atoms[i].resid) + \
                "_" + dnad.nodesAtmSel.atoms[i].segid

    df['resid']     = np.vectorize(getTagStr)(df["node"])

    ptnIXs = dnad.nodesAtmSel.select_atoms("protein").ix_array
    nclIXs = dnad.nodesAtmSel.select_atoms("nucleic").ix_array
    def getType(nodeIndx):

        if dnad.nodesAtmSel.atoms[nodeIndx].ix in ptnIXs:
            return "Aminoacid"

        elif dnad.nodesAtmSel.atoms[nodeIndx].ix in nclIXs:
            return "Nucleotide"

        else:
            return dnad.nodesAtmSel.atoms[nodeIndx].resname

    df["type"] = np.vectorize(getType)(df["node"])

    df["Interface"] = df["node"].apply( lambda x: x in dnad.contactNodesInter)

    # "Cleans" all -1 distances betweeen nodes not connected by any path.
    df.loc[ df["path_lens"] == 0, "distances" ] = 0
    
    df["window"] = window
    
    dataTmp.append(df.copy())
    del df
    
df = pd.concat(dataTmp)
del dataTmp


# In[39]:


# df.head()
df.tail()


# In[40]:


df[ (np.isin(df["node"],getNodeFromSel("segid " + ligandSegID, dnad.nodesAtmSel, dnad.atomToNode))) & (df["window"] == 0) ]


# # Add labels to selected residues
# 
# Using references form the literature

# In[41]:


df["Label"] = ""

tags = dict()

#trgtNodes = getNodeFromSel("segid " + ligandSegID, dnad.nodesAtmSel, dnad.atomToNode)
#trgtNode = getNodeFromSel("segid " + ligandSegID + " and name CA", dnad.nodesAtmSel, dnad.atomToNode)
tags["MHC A"] = getNodeFromSel("segid AP1 and name CA", dnad.nodesAtmSel, dnad.atomToNode)[0]
tags["MHC B"] = getNodeFromSel("segid BP1 and name CA", dnad.nodesAtmSel, dnad.atomToNode)[0]
tags["TCR A"] = getNodeFromSel("segid CP1 and name CA", dnad.nodesAtmSel, dnad.atomToNode)[0]
tags["TCR B"] = getNodeFromSel("segid DP1 and name CA", dnad.nodesAtmSel, dnad.atomToNode)[0]
tags["Peptide"] = getNodeFromSel("segid EP1 and name CA", dnad.nodesAtmSel, dnad.atomToNode)[0]

#"resname H2U and element N"
#tags["OMPn"] = getNodeFromSel("resname OMP and name N1", dnad.nodesAtmSel, dnad.atomToNode)[0]
#"resname H2U and element P"
#tags["OMPp"] = getNodeFromSel("resname OMP and name P", dnad.nodesAtmSel, dnad.atomToNode)[0]




for label, node in tags.items():
    if not node in df.node:
        print("Skiping node not found:",node)
        continue
    df.loc[ df.node == node, 'Label'] = label


# In[42]:


df.loc[ (df["resid"] == "Ile:1_AP1") & (df["window"] == 0)  ]


# ### Adds label and type information for all pairs of connected residues in the system

# In[43]:


carCorMat["iRes"] = carCorMat.apply(lambda row: df[ (df["node"] == row["i"]) & 
                               (df["targets"] == trgtNode[0])]["resid"].iloc[0] , axis=1)

carCorMat["jRes"] = carCorMat.apply(lambda row: df[ (df["node"] == row["j"]) & 
                               (df["targets"] == trgtNode[0])]["resid"].iloc[0] , axis=1)

carCorMat["iType"] = carCorMat.apply(lambda row: df[ (df["node"] == row["i"]) & 
                               (df["targets"] == trgtNode[0])]["type"].iloc[0] , axis=1)

carCorMat["jType"] = carCorMat.apply(lambda row: df[ (df["node"] == row["j"]) & 
                               (df["targets"] == trgtNode[0])]["type"].iloc[0] , axis=1)


# In[44]:


#carCorMat.head()


# In[45]:


#carCorMat.tail()


# In[46]:


# Create a copy only with interface connections, and check that i < j
carCorMatInterface = carCorMat[ carCorMat["EdgeType"] == "Interface" ]


# ### Compare network connectivity, network distance and cartesian distance

# In[47]:


# Select all nodes involved in at least one "Interface" connection.
tmpDF = carCorMat[ carCorMat["EdgeType"] == "Interface" ]

tmpNodeSet = set(tmpDF["i"])
tmpNodeSet.update( set(tmpDF["j"]) )

nodeContacs = []
for node in tmpNodeSet:

    tmp = tmpDF.loc[  (tmpDF["i"] == node) | (tmpDF["j"] == node) ]["Corr"]
    tmp2 = tmpDF.loc[  (tmpDF["i"] == node) | (tmpDF["j"] == node) ]["Cart"]
    
    label = df.loc[ df["node"] == node ]["resid"].unique()[0]
    
    nodeContacs.append( [node, int(tmp.size), 
                         tmp.mean(), sp.stats.sem( tmp ),
                         tmp2.mean(), sp.stats.sem( tmp2 ),
                         label] )

nodeContacs = pd.DataFrame(nodeContacs, 
                           columns=["Node", "NumContacts", "MeanCorr", "SEMCorr", 
                                    "MeanCart", "SEMCart", "label"])
nodeContacs = nodeContacs.fillna(0)

#tmpDF


# ### Vizualize 

# In[48]:


tempDF = tmp.filter(items=['i', 'iRes','Corr'])
tmpDF['EdgeType'].unique()


# In[49]:


#generate connections between TCR & [MHC + peptide]
tmpDF = carCorMat

#tempDF = carCorMat.filter(items=['i', 'iRes','Corr'])

tmpDF['iChain'] = tmpDF['iRes'].apply(lambda x: x.split('_')[1] if ':' in x else None)
tmpDF['jChain'] = tmpDF['jRes'].apply(lambda x: x.split('_')[1] if ':' in x else None)
TM_connections = [("AP1", "CP1"), ("AP1", "DP1"), 
                  ("BP1", "CP1"), ("BP1", "DP1"), 
                  ("CP1", "EP1"), ("DP1", "EP1"),
                  ("AP1", "EP1"), ("BP1", "EP1")]

# Filter the DataFrame
filtered_df = tmpDF[
    (tmpDF['iChain'] != tmpDF['jChain']) & 
    (tmpDF.apply(lambda row: (row['iChain'], row['jChain']) in TM_connections 
                             or (row['jChain'], row['iChain']) in TM_connections, axis=1))
]

swap_mask = filtered_df['jChain'].isin(['CP1', 'DP1']) & ~filtered_df['iChain'].isin(['CP1', 'DP1'])

# Swap columns where needed
filtered_df.loc[swap_mask, ['i', 'jRes', 'iRes', 'iChain', 'jChain']] = \
filtered_df.loc[swap_mask, ['j', 'iRes', 'jRes', 'jChain', 'iChain']].values


filtered_df = filtered_df.filter(items=['i','iRes', 'j','jRes', 'Corr', 'EdgeType'])

filtered_df.to_csv(os.path.join("./trial1_results", data_prefix + "_allconnect.csv"), index=False)

filtered_df






