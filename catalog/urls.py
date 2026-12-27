from django.urls import path, include
from django.views.generic import TemplateView

from . import views

urlpatterns = [
    # website views:
    path('', views.MainView.as_view(), name='main'),
    path('<int:tess_id>.<str:provenance_name>.<int:signal_id>', views.DetailsView.as_view(), name='details'),
    # the signal route has to come before the provenance route, because str also
    # matches digits: 0000091961.02 is signal 2, not a provenance named '02':
    path('<int:tess_id>.<int:signal_id>', views.DetailsView.as_view(), name='details'),
    path('<int:tess_id>.<str:provenance_name>', views.DetailsView.as_view(), name='details'),
    path('<int:tess_id>', views.DetailsView.as_view(), name='details'),
    path('about', TemplateView.as_view(template_name='static/about.html'), name='about'),
    path('news', views.NewsView.as_view(), name='news'),
    path('help', TemplateView.as_view(template_name='static/help.html'), name='help'),
    path('mast', views.MASTExport.as_view(), name='mast_export'),
    path('support', views.SupportPDF.as_view(), name='letter_of_support'),
    path('search', views.SearchView.as_view(), name='search'),
    path('search_results', views.SearchResultsView.as_view(), name='search_results'),
    path('ephem/<int:tess_id>', views.EphemView.as_view(), name='ephemeris_inspector'),
    path('triage/<int:tess_id>', views.TriageView.as_view(), name='triage'),
    path('accounts/', include('django.contrib.auth.urls')),
    path('accounts/profile/', views.profile, name='profile'),
    path('goodbye/', views.GoodbyeView.as_view(), name='goodbye'),
    path('change-password/', views.ChangePasswordView.as_view(), name='change_password'),
    path('reset-password/', views.ResetPasswordView.as_view(), name='reset_password'),

    # api testing frontend:
    path('test_api', views.TestApiView.as_view(), name='test_frontend'),

    # api views:
    path('api/test', views.ApiTestView.as_view(), name='test'),
    path('api/test_error', views.ApiTestErrorView.as_view(), name='test_error'),
    path('api/tic/syndicate_data', views.ApiSyndicateDataView.as_view(), name='syndicate_data'),
    path('api/tic/add', views.ApiTicAddView.as_view(), name='add_or_update_tic'),
    path('api/ephem/add', views.ApiEphemAddView.as_view(), name='add_ephemeris'),
    path('api/lombscargle', views.ApiLombScargleView.as_view(), name='lombscargle'),
    path('api/tic/<int:tess_id>/refine', views.ApiRefineEphemerisView.as_view(), name='refine_ephemeris'),
    path('api/tic/<int:tess_id>/lightcurve/<str:provenance>', views.ApiLightCurveView.as_view(), name='lightcurve'),
    path('api/tic/<int:tess_id>/periodogram/<str:provenance>', views.ApiPeriodogramView.as_view(), name='periodogram'),
    path('api/tic/<int:tess_id>/triage', views.ApiTriageView.as_view(), name='triage_api'),
    path('api/tic/<int:tess_id>/neighbors', views.ApiNeighborsView.as_view(), name='neighbors'),
    path('api/tic/<int:tess_id>/depths', views.ApiDepthsView.as_view(), name='depths'),
    path('api/job/<uuid:job_id>', views.ApiJobView.as_view(), name='job'),
]
