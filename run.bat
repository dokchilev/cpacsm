@echo off
chcp 65001 >nul
cd /d "%~dp0"
if not exist .venv\Scripts\python.exe (
  echo Создаю виртуальное окружение...
  py -m venv .venv
  if errorlevel 1 (echo Не удалось создать окружение. Установите Python 3.10-3.12 и добавьте его в PATH.& pause & exit /b 1)
  .venv\Scripts\python.exe -m pip install --upgrade pip
  .venv\Scripts\python.exe -m pip install -r requirements.txt
  if errorlevel 1 (echo Ошибка установки библиотек.& pause & exit /b 1)
)
.venv\Scripts\python.exe main.py
pause
