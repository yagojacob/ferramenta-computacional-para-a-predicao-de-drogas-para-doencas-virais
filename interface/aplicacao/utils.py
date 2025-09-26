import pandas as pd
import networkx as nx
import numpy as np
import os

os.chdir("C:/ic-yago - Copia/interface") #Se preferir, ative esta linha de código e coloque o caminho referente à sua máquina

def carregarArquivos():
  PxP = pd.read_csv("PxP.csv")
  DxP = pd.read_csv("DxP.csv")
  HxV = pd.read_csv("HxV.csv")
  nomesDrogas = pd.read_csv("nomesDrogas.csv")
  drug_virus = pd.read_csv("drug_virus.txt", delimiter=",")
  return PxP, DxP, HxV, drug_virus, nomesDrogas

def gerarGrafo(PxP):
  grafo = nx.Graph()
  for i in range(len(PxP)): 
    grafo.add_edge(str(PxP["proteinA_entrezid"][i]), str(PxP["proteinB_entrezid"][i]))
  return grafo

def filtragem(grafo, DxP, nomesDrogas, HxV):
  proteinas = list(grafo.nodes())
  dicionarioProteinas = {proteinas[i]: i for i in range(len(proteinas))}
  drogas = sorted(set(DxP["Drug"]))
  dicionarioDrogas = {str(drogas[i]): i for i in range(len(drogas))}
  dicionarioNomesDrogas = {str(nomesDrogas["DrugBank ID"][i]): nomesDrogas["Name"][i] for i in range(len(nomesDrogas["DrugBank ID"]))}
  virus = sorted(set(HxV["Virus"]))
  dicionarioVirus = {str(virus[i]): i for i in range(len(virus))}
  return dicionarioProteinas, dicionarioDrogas, dicionarioNomesDrogas, dicionarioVirus

def matrizDrogaPorProteina(DxP, dicionarioDrogas, dicionarioProteinas):
  DP = np.zeros((len(dicionarioDrogas), len(dicionarioProteinas)))
  for i in range(0, len(DxP)):
      linha = dicionarioDrogas.get(DxP["Drug"][i]) #retorna o índice da linha correspondente à droga
      coluna = dicionarioProteinas.get(str(DxP["Target"][i])) #proteianas associadas no arquivo de drogas
      if (linha is not None) and (coluna is not None):
        DP[linha][coluna] = 1
  return DP

def matrizProteinaPorVirus(HxV, dicionarioProteinas, dicionarioVirus):
  PV = np.zeros((len(dicionarioProteinas), len(dicionarioVirus)))
  for i in range(0, len(HxV)):
      linha = dicionarioProteinas.get(str(HxV["Protein"][i])) #proteinas associadas no arquivo de drogas
      coluna = dicionarioVirus.get(HxV["Virus"][i]) #retorna o índice da coluna correspondente ao vírus
      if (linha is not None) and (coluna is not None):
          PV[linha][coluna] = 1
  return PV

def kernelDePasseioAleatorio(grafo):
    MI = np.identity(len(grafo)) #matriz identidade
    MLN = nx.normalized_laplacian_matrix(grafo) #matriz laplaciana normalizada aaa
    m = 2 * MI - MLN
    M = np.linalg.matrix_power(m, 2)
    np.savetxt("kernel.csv", M, delimiter=',')
    return M

def matrizDrogaPorVirus(grafo, DP, PV):
  kPxP = kernelDePasseioAleatorio(grafo)
  DPk = DP @ kPxP
  np.savetxt("DPk.csv", DPk, delimiter=',')
  m_DrogaPorVirus = (DP @ kPxP) @ PV
  np.savetxt("m_DrogaPorVirus.csv", m_DrogaPorVirus, delimiter=',')
  return m_DrogaPorVirus

def matrizTopKernel(m_DrogaPorVirus):
  matrizTopKernelValores = np.sort(m_DrogaPorVirus, axis=0)[::-1, :]
  matrizTopKernelIndices = np.argsort(m_DrogaPorVirus, axis=0)[::-1, :] 
  return np.array(matrizTopKernelValores), np.array(matrizTopKernelIndices)

def associacoes(drug_virus, dicionarioDrogas, dicionarioVirus):
  m_Associacoes = np.zeros((len(dicionarioDrogas), len(dicionarioVirus)), dtype=int)
  for i in range(len(drug_virus)):
    virus = drug_virus.loc[i, "Virus"] #linhas variáveis e primeira coluna (vírus) fixa
    droga = drug_virus.loc[i, "Drug"] #linhas variáveis e segunda coluna (drogas) fixa
    if droga in dicionarioDrogas and virus in dicionarioVirus: #considera-se apenas as drogas existentes nos nossos dicionários que estão sendo usados como bases de dados
      m_Associacoes[dicionarioDrogas[droga], dicionarioVirus[virus]] = 1
  # np.savetxt("m_Associacoes.csv", m_Associacoes, delimiter=',')
  listaAssociacoes = list()
  for i in range(m_Associacoes.shape[1]):
    x = sum(m_Associacoes[:, i])
    listaAssociacoes.append(x)
  indicesVirusComAssociacoes = list()
  for i in range(len(listaAssociacoes)):
    if listaAssociacoes[i] != 0:
        indicesVirusComAssociacoes.append(i)
  return m_Associacoes, indicesVirusComAssociacoes

def data():
  PxP, DxP, HxV, drug_virus, nomesDrogas = carregarArquivos()
  grafo = gerarGrafo(PxP)
  dicionarioProteinas, dicionarioDrogas, dicionarioNomesDrogas, dicionarioVirus = filtragem(grafo, DxP, nomesDrogas, HxV)
  DP, PV = matrizDrogaPorProteina(DxP, dicionarioDrogas, dicionarioProteinas), matrizProteinaPorVirus(HxV, dicionarioProteinas, dicionarioVirus)
  DPk = np.loadtxt("DPk.csv", delimiter=",")
  m_DrogaPorVirus = np.loadtxt("m_DrogaPorVirus.csv", delimiter=",") #matrizDrogaPorVirus(grafo, DP, PV)
  m_Associacoes, indicesVirusComAssociacoes = associacoes(drug_virus, dicionarioDrogas, dicionarioVirus)
  m_TopKernelValores, m_TopKernelIndices = matrizTopKernel(m_DrogaPorVirus)
  dados = {"proteinas": dicionarioProteinas, "drogas": dicionarioDrogas, "nomesDrogas": dicionarioNomesDrogas, "virus": dicionarioVirus, "grafo": grafo, "m_DrogaPorVirus": m_DrogaPorVirus, "m_Associacoes": m_Associacoes, "indicesVirusComAssociacoes": indicesVirusComAssociacoes, "m_TopKernelValores": m_TopKernelValores, "m_TopKernelIndices": m_TopKernelIndices, "DxP": DxP, "HxV": HxV, "DP": DP, "PV": PV, "DPk": DPk}
  return dados

def melhoresDrogasPorVirus(dados, virus=None, hosts_manual=None):
  indiceParaIDDrogas = {indice: nome for nome, indice in dados["drogas"].items()} #Invertendo o dicionário de drogas, isto é, droga: índice para índice: droga
  dicionarioNomesDrogas = dados["nomesDrogas"]
  if hosts_manual:
    colunas_hosts = [dados["proteinas"][h.strip()] for h in hosts_manual.split(",") if h.strip() in dados["proteinas"]]  # Converte a string em lista de inteiros (exemplo: "1, 12, 456, 7" → [1, 12, 456, 7])
    scores = (dados["DPk"][:, colunas_hosts]).sum(axis=1)
    virus = None
  else:
    if virus is None or virus not in dados["virus"]:
      virus = list(dados["virus"].keys())[0] #Seleciona o primeiro vírus como padrão para exibição/caso nenhum tenha sido escolhido
    indiceVirus = dados["virus"].get(virus)
    scores = dados["m_DrogaPorVirus"][:, indiceVirus] #Selecionando a coluna do vírus com as respectivas drogas (linhas)
  listaDrogas = list()
  for i in range(len(scores)):
    drugID = indiceParaIDDrogas[i]
    nomeDroga = dicionarioNomesDrogas.get(drugID, "Nome não encontrado no banco de dados")
    listaDrogas.append((drugID, nomeDroga, round(scores[i], 4)))
  listaDrogas.sort(key=lambda x: x[2], reverse=True) #Ordenação descresente a partir dos segundos elementos das tuplas ("droga", score)
  nomesVirus = list(dados["virus"].keys())
  return listaDrogas, virus, nomesVirus

def matrizHostsVirus(dados):
  m = np.zeros((len(dados["proteinas"]), len(dados["virus"])))
  for i in range(0, len(dados["HxV"])):
      linha = dados["proteinas"].get(str((dados["HxV"])["Protein"][i])) #proteinas associadas no arquivo de drogas
      coluna = dados["virus"].get((dados["HxV"])["Virus"][i]) #retorna o índice da coluna correspondente ao vírus
      if (linha is not None) and (coluna is not None):
          m[linha][coluna] = 1
  return m

def hostsVirus(dados):
  m = matrizHostsVirus(dados)
  dicionarioHostsVirus = dict()
  for virus in dados["virus"]:
    indiceVirus = dados["virus"].get(virus)
    proteinasVirus = np.where(m[:, indiceVirus] == 1)[0].tolist() #índices das proteínas em que há associações com o vírus, isto é, proteinasVirus = [i for i in range(m.shape[0]) if m[i][indiceVirus] == 1]
    dicionarioHostsVirus[virus] = proteinasVirus
  return dicionarioHostsVirus

def matrizAlvosDrogas(dados):
  m = np.zeros((len(dados["drogas"]), len(dados["proteinas"])))
  for i in range(0, len(dados["DxP"])):
      linha = dados["drogas"].get((dados["DxP"])["Drug"][i]) #retorna o índice da linha correspondente à droga
      coluna = dados["proteinas"].get(str((dados["DxP"])["Target"][i])) #proteinas associadas no arquivo de drogas
      if (linha is not None) and (coluna is not None):
        m[linha][coluna] = 1
  return m

def alvosDrogas(dados):
  m = matrizAlvosDrogas(dados)
  dicionarioAlvosDrogas = dict()
  for droga in dados["drogas"]:
    indiceDroga = dados["drogas"].get(droga)
    proteinasDroga = np.where(m[indiceDroga, :] == 1)[0].tolist() #índices das proteínas em que há associações com a droga, isto é, proteinasDrogas = [i for i in range(m.shape[1]) if m[indiceDroga][i] == 1]
    dicionarioAlvosDrogas[droga] = proteinasDroga
  return dicionarioAlvosDrogas

def rede(dados, hosts, alvos):
  dicionarioIndiceProteina = {str(proteina): indice for proteina, indice in dados["proteinas"].items()}
  subgrafo = nx.Graph()
  hosts_validos = [h for h in hosts if str(h) in dicionarioIndiceProteina]
  alvos_validos = [a for a in alvos if str(a) in dicionarioIndiceProteina]
  alvos_ocultos = list()
  hosts_ocultos = list()
  k = 20
  if len(hosts_validos) > k:
    hosts_validos, hosts_ocultos = selecionar_top_proteinas(dados, hosts_validos, k)
  if len(alvos_validos) > k:
    alvos_validos, alvos_ocultos = selecionar_top_proteinas(dados, alvos_validos, k)
  for host in hosts_validos:
    for alvo in alvos_validos: 
      try: #Garante que se não houver caminho entre os nós, não haverá erro
        caminho = nx.shortest_path(dados["grafo"], str(host), str(alvo))
        nx.add_path(subgrafo, caminho)
      except nx.NetworkXNoPath: #Garante que se não houver caminho entre os nós, não haverá erro
        continue
  alvos_ocultos = sorted(set(alvos_ocultos))
  return subgrafo, alvos_ocultos, hosts_ocultos

def centralidades(subgrafo):
  if subgrafo is None or subgrafo.number_of_nodes() == 0:
    return {}, {}, {}
  centralidade_grau = nx.degree_centrality(subgrafo)
  centralidade_betweenness = nx.betweenness_centrality(subgrafo)
  centralidade_closeness = nx.closeness_centrality(subgrafo)
  return centralidade_grau, centralidade_betweenness, centralidade_closeness

def selecionar_top_proteinas(dados, p_validos, k):
  grafo = dados["grafo"]
  p_existentes = p_validos
  p_ordenados = sorted(p_existentes, key=lambda n: grafo.degree(n), reverse=True) # Ordena por grau decrescente de centralidade de grau
  top_p = p_ordenados[:k] #Seleciona as k primeiras proteínas por centralidade de grau
  p_ocultos = sorted(p_ordenados[k:], key=lambda n: int(n)) #Retorna as proteínas ocultas em ordem numérica
  return top_p, p_ocultos