#!/bin/bash
# 在 SageMath Docker 容器中安装 coxeter3 C 扩展
# 运行方式: docker run --user root ... bash install_coxeter3.sh
set -e

echo "=== Step 1: 安装编译工具 ==="
apt-get update -qq
apt-get install -y -qq git gcc g++ make > /dev/null 2>&1

echo "=== Step 2: 编译 coxeter3 C++ 库 (位置无关代码) ==="
cd /tmp
git clone https://github.com/tscrim/coxeter.git coxeter3_src 2>/dev/null || true
cd coxeter3_src
make clean 2>/dev/null || true

# 直接用 -fPIC 编译所有 .cpp 文件
for f in *.cpp; do
    echo "  编译: $f"
    g++ -fPIC -O2 -c "$f" -o "$(basename $f .cpp).o"
done

# 创建共享库 (排除 main.o)
g++ -shared -fPIC -o libcoxeter3.so $(ls *.o | grep -v main.o)
cp libcoxeter3.so /usr/local/lib/
ldconfig

# 也创建静态库
ar rcs libcoxeter3.a *.o
cp libcoxeter3.a /usr/local/lib/

# 安装头文件 - 按 cython 期望的 "coxeter/" 路径
mkdir -p /usr/local/include/coxeter
cp *.h /usr/local/include/coxeter/

echo "=== Step 3: 编译 Sage Cython 绑定 ==="
SAGE_PKG=/home/sage/sage/local/var/lib/sage/venv-python3.12.5/lib/python3.12/site-packages
COXETER3_DIR=/tmp/coxeter3_src

cd $SAGE_PKG/sage/libs/coxeter3

export CPATH=$COXETER3_DIR:$CPATH
export LIBRARY_PATH=/usr/local/lib:$LIBRARY_PATH
export LD_LIBRARY_PATH=/usr/local/lib:$LD_LIBRARY_PATH

# 用 cython 编译 .pyx -> .cpp
cython3 --cplus -I $COXETER3_DIR -I $SAGE_PKG coxeter.pyx -o coxeter.cpp 2>&1 || \
  sage -python3 -c "
from Cython.Build import cythonize
cythonize('coxeter.pyx', include_path=['$COXETER3_DIR', '$SAGE_PKG'])
" 2>&1

# 编译 C++ -> .so
PYTHON_INC=$(sage -python3 -c "import sysconfig; print(sysconfig.get_path('include'))")
echo "Python include: $PYTHON_INC"

g++ -shared -fPIC -O2 \
    -I/usr/local/include \
    -I$COXETER3_DIR \
    -I$PYTHON_INC \
    -I$SAGE_PKG \
    -L/usr/local/lib \
    coxeter.cpp \
    -lcoxeter3 \
    -o coxeter.cpython-312-x86_64-linux-gnu.so 2>&1

echo "=== Step 4: 验证安装 ==="
export LD_LIBRARY_PATH=/usr/local/lib:$LD_LIBRARY_PATH
sage -python3 -c "
from sage.libs.coxeter3.coxeter_group import CoxeterGroup
print('✓ coxeter3 C 扩展安装成功!')
" 2>&1

echo "=== 完成 ==="
