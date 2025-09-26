from django.test import TestCase
import pandas as pd

# Create your tests here.

a = pd.read_csv("m_DrogaPorVirus")
print(a[0][1])