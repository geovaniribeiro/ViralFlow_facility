#!/bin/bash

echo ">>> INSTALAÇÃO DO VIRALFLOW INICIANDO!"

read -p "Pressione ENTER para continuar..."

# Atualizar e instalar pacotes necessários
sudo apt update -y && \
sudo apt upgrade -y && \
sudo apt install curl git python3-pip uidmap -y

code_path=$(pwd)

#Acessamento a home usando o sudo
#cd $(getent passwd $SUDO_USER | cut -d: -f6)

cd $HOME

curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/1.5.7 | tar -xvj bin/micromamba
./bin/micromamba shell init -s bash -p ~/micromamba
source ~/.bashrc

# Adiciona o micromamba ao PATH explicitamente
export PATH="$HOME/bin:$PATH"

# Inicializa o shell para micromamba
eval "$(micromamba shell hook --shell bash)"

# Carregar manualmente as alterações feitas no ~/.bashrc no ambiente atual
export MAMBA_EXE="$HOME/bin/micromamba"
export MAMBA_ROOT_PREFIX="$HOME/micromamba"
__mamba_setup="$("$MAMBA_EXE" shell hook --shell bash --root-prefix "$MAMBA_ROOT_PREFIX" 2> /dev/null)"
if [ $? -eq 0 ]; then
    eval "$__mamba_setup"
else
    alias micromamba="$MAMBA_EXE"  # Fallback para ativar manualmente, se necessário
fi
unset __mamba_setup

micromamba activate

micromamba env remove -n viralflow # remove o ambiente antigo

# Clonar repositório do ViralFlow e configurar o ambiente
git clone https://github.com/WallauBioinfo/ViralFlow
cd ViralFlow/

    # Criar env_adapted.yml sem risco de erro de indentação
        printf '%s\n' \
          "name: viralflow" \
          "channels:" \
          "  - wallaulab" \
          "  - conda-forge" \
          "  - bioconda" \
          "  - pkgs/main" \
          "  - conda-forge/label/main" \
          "  - conda-forge/label/cf201901" \
          "  - bioconda/label/cf201901" \
          "dependencies:" \
          "  - python>=3.8" \
          "  - pip" \
          "  - setuptools" \
          "  - wheel" \
          "  - biopython" \
          "  - numpy" \
          "  - pandas" \
          "  - nextflow=22.04.0" \
          "  - entrez-direct" \
          "  - openjdk=17" \
          "  - procps-ng" \
          "  - spython=0.3.1" \
          "  - singularityce=3.11.4" > envs/amd64.yml

#yes | micromamba env create -f envs/env.yml --yes
yes | micromamba env create -f envs/amd64.yml --yes # ou envs/arm64.yml

micromamba activate viralflow

# Instalar o ViralFlow no modo de desenvolvimento
pip install -e .

# Criar links simbólicos para mksquashfs e unsquashfs
MKSQUASHFS_BIN=$([ -x /usr/bin/mksquashfs ] && echo "/usr/bin/mksquashfs" || echo "$CONDA_PREFIX/bin/mksquashfs")
UNSQUASHFS_BIN=$([ -x /usr/bin/unsquashfs ] && echo "/usr/bin/unsquashfs" || echo "$CONDA_PREFIX/bin/unsquashfs")
sudo ln -sf "$MKSQUASHFS_BIN" /usr/local/bin/mksquashfs
sudo ln -sf "$UNSQUASHFS_BIN" /usr/local/bin/unsquashfs

#instalar Singularity manualmente
yes | micromamba install -c wallaulab singularityce --yes

# Baixar imagem e construir os containers
yes | viralflow build-containers

# Verificar se o comando anterior foi bem-sucedido (código de saída 0 significa sucesso)
if [ $? -eq 0 ]; then
    # Se não houver erro, exibe a mensagem de sucesso
    echo ""
    echo ""
    echo '##############################################################################';
    echo '########################## ViralFlow Instalado! ##############################';
    echo '##############################################################################';
    echo ''
else
    # Se houver erro, exibe a mensagem de erro
    echo ""
    echo ""
    echo '##############################################################################';
    echo '########################## Erro na instalação do ViralFlow! ##################';
    echo '##############################################################################';
    echo ''
fi
