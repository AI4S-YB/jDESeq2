@echo off
setlocal
set "JAR=%~dp0build\deseq2-pure-java.jar"
if not exist "%JAR%" (
    echo Missing pure JAR. Build with: ant -f build-pure-java.xml pure-java-fat-jar 1>&2
    exit /b 1
)
java -Xmx4g -cp "%JAR%" org.deseq2.gui.DESeqGUI %*
exit /b %errorlevel%
