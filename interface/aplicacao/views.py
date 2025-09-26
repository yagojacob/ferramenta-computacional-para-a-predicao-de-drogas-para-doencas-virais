from django.shortcuts import render
from django.http import HttpResponse
import json
from networkx.readwrite import json_graph
from .utils import *

def index(request):
    dados = data()
    virus = request.GET.get("virus") or None
    hosts_manual = request.GET.get("hosts_manual") or None #Parâmetro GET para hosts manuais
    hosts = list()
    hosts_inexistentes = list()
    listaDrogas, virus, nomesVirus = melhoresDrogasPorVirus(dados, virus, hosts_manual)
    nomesVirus = sorted(nomesVirus) #Ordem alfabética de vírus
    dicionarioHosts = hostsVirus(dados)
    dicionarioAlvos = alvosDrogas(dados)
    droga = request.GET.get("droga") #Ao selecionar a droga...
    grafo_json = None #... gerar um grafo
    subgrafo = None
    alvos_ocultos = list()
    hosts_ocultos = list()
    centralidades_lista = list()
    centralidade_grau, centralidade_betweeness, centralidade_closeness = None, None, None
    if droga:
        if hosts_manual:
            candidatos = [h.strip() for h in hosts_manual.split(",") if h.strip()]  # Converte a string em lista de strings (exemplo: "P1, P12, P456, P7" → ["P1", "P12", "P456", "P7"]
            hosts = [h for h in candidatos if h in dados["proteinas"]] # Filtra apenas os hosts que existem no dicionário de proteínas
            hosts_inexistentes = [h for h in candidatos if h not in dados["proteinas"]] # Lista de hosts que não existem no dicionário de proteínas
            virus = None # Ignoramos o vírus previamente selecionado caso as hosts manuais estejam preenchidas
        else:
            hosts = dicionarioHosts.get(str(virus), []) #Se encontrar retorna a lista de proteínas hosts; caso contrário, uma lista vazia
            hosts_inexistentes = list()
        alvos = dicionarioAlvos.get(str(droga), []) #Se encontrar retorna a lista de proteínas alvos; caso contrário, uma lista vazia
        hosts = [str(h) for h in hosts] #Padronizando os hosts como strings
        alvos = [str(a) for a in alvos] #Padronizando os alvos como strings
        subgrafo, alvos_ocultos, hosts_ocultos = rede(dados, hosts, alvos)
        for proteina in subgrafo.nodes():
            if proteina in hosts:
                if proteina in alvos or proteina in alvos_ocultos:
                    subgrafo.nodes[proteina]["group"] = "ambos"
                else:
                    subgrafo.nodes[proteina]["group"] = "host"
            elif proteina in alvos:
                subgrafo.nodes[proteina]["group"] = "alvo"
            elif proteina in alvos_ocultos:
                subgrafo.nodes[proteina]["group"] = "alvo_oculto"
            else:
                subgrafo.nodes[proteina]["group"] = "intermediario"
        centralidade_grau, centralidade_betweenness, centralidade_closeness = centralidades(subgrafo)
        for no in subgrafo.nodes():
            centralidades_lista.append({
                "proteina": no,
                "grau": float(centralidade_grau.get(no, 0.0)),
                "betweenness": float(centralidade_betweenness.get(no, 0.0)),
                "closeness": float(centralidade_closeness.get(no, 0.0)),
                "grupo": subgrafo.nodes[no].get("group", "")
            })
        def _proteina(item):
            try:
                return (0, int(item["proteina"]))
            except Exception:
                return (1, str(item["proteina"]))
        centralidades_lista = sorted(centralidades_lista, key=_proteina) #Ordenar por número da proteína (int) e depois por string (caso haja)
        grafo_json = json.dumps(json_graph.node_link_data(subgrafo, edges="links"))
    if virus:
        hosts_manual = None #Se um vírus for selecionado, limpar o campo de hosts manuais
    contexto = {"listaDrogas": listaDrogas, "virusEscolhido": virus, "nomesVirus": nomesVirus, "grafo_json": grafo_json, "drogaEscolhida": droga, "centralidade_grau": centralidade_grau, "centralidade_betweeness": centralidade_betweeness, "centralidade_closeness": centralidade_closeness, "alvos_ocultos": alvos_ocultos if droga else [], "hosts_ocultos": hosts_ocultos if droga else [], "centralidades_lista": centralidades_lista, "hosts_inexistentes": hosts_inexistentes, "hosts_manual": hosts_manual}
    return render(request, "aplicacao/home.html", contexto)