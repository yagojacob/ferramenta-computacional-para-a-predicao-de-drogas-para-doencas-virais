import matplotlib.pyplot as plt
import numpy as np
import statistics as st
from utils import *

def recallValorFixo(dicionarioDrogas, m_Associacoes, indicesVirusComAssociacoes, m_TopKernelValores, m_TopKernelIndices):
  k = int(input("Digite o valor de k, isto é, a quantidade de valores para ranqueamento: "))
  while k > len(dicionarioDrogas):
    print(f"Erro. No momento suporta-se apenas no máximo {len(dicionarioDrogas)} drogas, conforme base de dados.")
    k = int(input("Digite o valor de k, isto é, a quantidade de valores para ranqueamento: "))
  tvp = predicoes(k, m_Associacoes, indicesVirusComAssociacoes, m_TopKernelValores, m_TopKernelIndices)[1]
  return tvp

def recallMedio(dicionarioVirus, m_DrogaPorVirus, m_Associacoes, indicesVirusComAssociacoes):
  valores_k = [50, 100, 250, 500, 750, 1000, 1500, 2000, 2197]
  m_TopKernelValores, m_TopKernelIndices = matrizTopKernel(m_DrogaPorVirus)
  somatoria = np.zeros(len(dicionarioVirus), dtype=float) #inicia lista "zerada"
  for k in valores_k:
    _, tvp = predicoes(k, m_Associacoes, indicesVirusComAssociacoes, m_TopKernelValores, m_TopKernelIndices)
    recalls = np.array([tvp[v][-1] for v in indicesVirusComAssociacoes]) #Pega o último valor de cada vírus (maior recall)
    somatoria[indicesVirusComAssociacoes] += recalls
  listaRecallMedio = somatoria/len(valores_k)
  listaRecallMedio = np.round(listaRecallMedio, 3)
  return listaRecallMedio

def predicoes(k, m_Associacoes, indicesVirusComAssociacoes, m_TopKernelValores, m_TopKernelIndices): #recall, curva de roque #tava descomentada
  tvp = dict()
  tfp = dict()
  for virus in indicesVirusComAssociacoes:
    kTopDrogas = m_TopKernelIndices[:k, virus]
    kTopValores = m_TopKernelValores[:k, virus] #coluna
    primeiro = np.max(kTopValores)
    ultimo = np.min(kTopValores)
    tvpVirus = list()
    tfpVirus = list()
    cortes = np.linspace(primeiro, ultimo, num=1000)
    for corte in cortes:
      positivos = np.sum(kTopValores >= corte) #Valores acima do corte - corrigir para comprovados cientificamente
      verdadeirosPositivos = int(np.sum(m_Associacoes[kTopDrogas[kTopValores >= corte], virus])) #verificar!
      positivosReais =  int(np.sum(m_Associacoes[:, virus]))
      negativos = np.sum(kTopValores < corte) #Valores abaixo do corte
      falsosPositivos = positivos - verdadeirosPositivos
      tvpVirus.append((verdadeirosPositivos/positivosReais) if positivosReais != 0 else 0)
      tfpVirus.append(falsosPositivos/(falsosPositivos + negativos) if (falsosPositivos + negativos) != 0 else 0)
    tvp[virus] = tvpVirus
    tfp[virus] = tfpVirus
  return tfp, tvp

def bloxpotrecalls(dicionarioVirus, m_DrogaPorVirus, m_Associacoes, indicesVirusComAssociacoes):
  valores_k = [50, 100, 250, 500, 750, 1000, 1500, 2000, 2197]
  resultados_tvp = {k: [] for k in valores_k}
  for k in valores_k:
    _, tvp = predicoes(k, dicionarioVirus, m_DrogaPorVirus, m_Associacoes)
    for virus in indicesVirusComAssociacoes:
      if virus in tvp and len(tvp[virus]) > 0:
        resultados_tvp[k].append(max(tvp[virus]))
  dados = [resultados_tvp[k] for k in sorted(resultados_tvp.keys())] #sorted para organizar os valores em ordem crescente para a geração do boxplot
  labels = [f"k = {k}" for k in sorted(resultados_tvp.keys())]
  plt.figure(figsize=(10,6))
  plt.boxplot(dados, labels=labels)
  plt.title('Boxplot do Recall para diferentes k')
  plt.ylabel('Recall')
  plt.xlabel('Valor de k')
  plt.grid(axis='y', linestyle='--', alpha=0.7)
  plt.show()

def curvaROC(dicionarioDrogas, m_Associacoes, indicesVirusComAssociacoes, m_TopKernelValores, m_TopKernelIndices):
  k = len(dicionarioDrogas)
  tfp, tvp = predicoes(k, m_Associacoes, indicesVirusComAssociacoes, m_TopKernelValores, m_TopKernelIndices)
  listaAUC = list()
  for virus in tvp:
    plt.figure()
    plt.plot(tfp[virus], tvp[virus], color='blue', label='Curva ROC')
    plt.plot([0, 1], [0, 1], color='red', linestyle='--', label='Classificador Aleatório')
    plt.xlabel('Taxa de Falsos Positivos (FPR)')
    plt.ylabel('Taxa de Verdadeiros Positivos (TPR)')
    plt.title(f'Curva ROC -  Vírus #{virus}') #"{dicionarioVirus.keys()[virus]}" - 
    auc_score = np.trapezoid(tvp[virus], tfp[virus])
    listaAUC.append(auc_score)
    plt.text(0.6, 0.3, f"AUC = {auc_score:.2f}", bbox=dict(facecolor='white', alpha=0.8))
    plt.legend()
    plt.show()
    listaAUC = [float(i) for i in listaAUC]
  return listaAUC

def boxplotAUCs(listaAUC):
  print(listaAUC)
  media = st.mean(listaAUC)
  mediana = st.median(listaAUC)
  print(f"Média: {media}")
  print(f"Mediana: {mediana}")
  plt.figure(figsize=(8,6))
  box = plt.boxplot(listaAUC)
  box_patch = box["boxes"][0] # Acessa o objeto da caixa do boxplot
  x_min, x_max = min(box_patch.get_xdata()), max(box_patch.get_xdata()) # Pega os limites da caixa para desenhar linhas apenas dentro dela
  plt.hlines(media, x_min, x_max, color="blue", linestyle="-", linewidth=1.5, label=f"Média = {media:.3f}") #Desenha a linha média dentro dos limites da caixa
  plt.hlines(mediana, x_min, x_max, color="red", linestyle="-", linewidth=1.5, label=f"Mediana = {mediana:.3f}") #Desenha a linha mediana dentro dos limites da caixa
  plt.title(f"Boxplot das AUCs")
  plt.ylabel("AUC")
  plt.show()