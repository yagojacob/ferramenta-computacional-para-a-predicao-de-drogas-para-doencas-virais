from django.db import models

# Create your models here - "coisas" a serem armazenadas no banco de dados.

class virus(models.Model):
    virus_text = models.CharField(max_length=15)

class drogas(models.Model):
    drogas_text = models.CharField(max_length=15)