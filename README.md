# FootingsEC7

Aplicação de engenharia para análise e dimensionamento de fundações superficiais e conjuntos de sapatas e vigas de equilíbrio, com base na NP EN 1997-1 e na NP EN 1992-1-1 (primeira geração, Anexos Nacionais portugueses).

## Estado do desenvolvimento — v2.2.1-candidate

A revisão local mais recente inclui:
- análise de redes de fundações e contacto solo–estrutura com OpenSeesPy 3.8.0;
- otimização da montagem do contacto, execução por processos independentes no motor experimental e cache opcional;
- interface com pesquisa, filtros e ordenação; exportação seletiva dos resultados atuais;
- memórias PDF integral e síntese técnica, HTML navegável e XLSX com referências regulamentares;
- representação esquemática de sapatas, vigas, pilares e paredes e quadros de armaduras propostas/adotadas, sem confundir os estados.

**Evidência local:** 847 testes aprovados em Linux com OpenSeesPy real. Esta evidência refere-se ao código de trabalho, não a uma compilação Windows nem a uma validação independente integral.

**Estado da distribuição:** o código-fonte atualizado e o executável Windows ainda não se encontram publicados neste repositório. A publicação do código e a compilação nativa são etapas distintas. Não existe ainda uma release estável validada.

## Compilação Windows x64 (após integração do código)

Pré-requisitos: Python 3.12 x64 e Microsoft Visual C++ Redistributable x64.

```powershell
powershell -ExecutionPolicy Bypass -File packaging/build_windows.ps1
```

O processo executa os testes, compila a aplicação com PyInstaller e verifica o motor nativo, o ícone e a exportação XLSX/PDF. O pacote one-dir requer a pasta `_internal` junto ao executável. Consultar as [Actions](https://github.com/lutondatomalela/FootingsEC7/actions) e [Releases](https://github.com/lutondatomalela/FootingsEC7/releases) para resultados efetivamente publicados.

A redistribuição pública de binários e dependências deve respeitar as respetivas licenças, incluindo OpenSeesPy. A distribuição com motor incorporado não está autorizada por este README.

## Referencial e limites

- EC2: §6.1–6.5, §7.2–7.3, §8.3–8.4 e §9.8.2.
- EC7: §2.4.7.3.4.2 (DA1), §6.5 e §6.6; Anexo D, quando aplicável.
- A convergência e o equilíbrio numérico não demonstram por si só a segurança regulamentar. A nova formulação contínua permanece experimental e bloqueada para dimensionamento. A qualificação dos cortes físicos, das regiões D, da pormenorização e a cobertura geotécnica continuam condicionadas.
- A tensão admissível não é automaticamente convertida em resistência de cálculo do terreno (qRd).

Ferramenta de apoio ao projetista, em desenvolvimento. Não constitui certificação de conformidade nem substitui a verificação de engenharia.
